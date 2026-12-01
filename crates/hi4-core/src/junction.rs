//! 向きを扱う合流部（段階 2b．仕様 S-06）．`docs/model/eq-junction.md` の E-J01〜E-J05．
//!
//! 合流部は体積を持たない点．未知数は静圧 $p_J$ だけで，$\sum_j \dot m_j = 0$（E-J03）を挟み込みの割線法で解く．
//! 入る枝は $p_J$ しか見ないので，$p_J$ を決めれば向きが決まる．出る枝は，自分の流量に依る全圧の損失を含めて，
//! 1 変数の単調な方程式を挟み込みで解く（流量が 0 に近づくと損失の項は連続に 0 へ落ちるので，向きの切り替わりで飛ばない）．

use crate::end::EndConfig;
use crate::pipe::{EndResult, Error, Pipe};
use crate::thermo::{RealGas, ThermoFail, Warm};
use crate::gas::Gas;
use crate::NY;

/// 枝の数の上限（ヒープを確保しないため）．
pub const MAX_BRANCH: usize = 8;

/// 合流部の設定．
#[derive(Clone, Debug)]
pub struct JunctionConfig {
    pub name: String,
    /// 角度の係数 $C_\theta$（E-J01．既定 0.75）
    pub c_theta: f64,
}

impl JunctionConfig {
    /// 角度の係数を既定（0.75）にした設定．
    pub fn new(name: &str) -> Self {
        JunctionConfig { name: name.to_string(), c_theta: 0.75 }
    }
}

/// 合流部の解き方の記録（S-06 の「測ること」1）．
#[derive(Clone, Copy, Debug, Default)]
pub struct JunctionStats {
    pub solves: u64,
    pub outer: u64,
    pub inner: u64,
    pub max_outer: u32,
    pub max_inner: u32,
    /// 外側の反復の回数の度数：1〜2，3〜5，6〜10，11〜20，21〜50，51〜
    pub hist: [u64; 6],
    /// 枝の向きが前の段と入れ替わった段の数
    pub flips: u64,
}

/// 枝：管の番号，端（左か），向き $\varphi_j$ [rad]．
#[derive(Clone, Copy, Debug)]
pub struct Branch {
    pub pipe: usize,
    pub left: bool,
    pub phi: f64,
}

/// 合流部の状態．
#[derive(Clone, Debug)]
pub struct Junction {
    pub cfg: JunctionConfig,
    pub branches: Vec<Branch>,
    /// 静圧 $p_J$，比全 enthalpy $H_J$，組成，温度，凍結した比熱比と気体定数
    pub p: f64,
    pub h: f64,
    pub y: [f64; NY],
    pub t: f64,
    pub gamma: f64,
    pub r: f64,
    pub stats: JunctionStats,
    warm: Warm,
    /// 前の段の枝の向き（入るなら真）
    dir: [bool; MAX_BRANCH],
    /// 前の評価の，出る枝の流量（内側の区間を，その近くから作る．速さのため）
    m_last: [f64; MAX_BRANCH],
    /// 前の解きの，流量の和の p_J についての傾き（外側の 2 つ目の試しの値を割線で決める．速さのため）
    slope: f64,
    /// 出る枝ごとの，内側の残差 g の流量についての傾き（内側の 2 つ目の試しの値を割線で決める．速さのため）
    gslope: [f64; MAX_BRANCH],

    /// ステップの初めの値（系が途中で止めたときに戻す．外部のレビュー 3 の P1-6-3）
    saved: Snap,
}

/// 合流部の状態の写し（ステップの初め）．
#[derive(Clone, Copy, Debug, Default)]
struct Snap {
    p: f64,
    h: f64,
    y: [f64; NY],
    t: f64,
    gamma: f64,
    r: f64,
    dir: [bool; MAX_BRANCH],
    stats: JunctionStats,
    m_last: [f64; MAX_BRANCH],
    slope: f64,
    gslope: [f64; MAX_BRANCH],
}

/// ある $p_J$ での評価の結果．
#[derive(Clone, Copy)]
struct Eval {
    s: f64,
    abs: f64,
    res: [Option<EndResult>; MAX_BRANCH],
    m: [f64; MAX_BRANCH],
    h: f64,
    y: [f64; NY],
    t: f64,
    gamma: f64,
    r: f64,
    inner: u32,
    /// 出る枝のどれかで，容器の圧力が正でいられる範囲に根が無く，流量を限界に置いた（試しの p_J が解から遠いときに起きる．解でそうなら誤り）
    limited: bool,
}

const MAX_IT: u32 = 200;

impl Junction {
    pub fn new(cfg: JunctionConfig, branches: Vec<Branch>) -> Self {
        Junction { cfg, branches, p: 0.0, h: 0.0, y: [0.0; NY], t: 300.0, gamma: 1.4, r: 287.0, stats: JunctionStats::default(), warm: Warm::default(), dir: [false; MAX_BRANCH], m_last: [0.0; MAX_BRANCH], slope: 0.0, gslope: [0.0; MAX_BRANCH], saved: Snap::default() }
    }

    /// ステップの初めの状態を写す．
    pub fn save(&mut self) {
        self.saved = Snap { p: self.p, h: self.h, y: self.y, t: self.t, gamma: self.gamma, r: self.r, dir: self.dir, stats: self.stats, m_last: self.m_last, slope: self.slope, gslope: self.gslope };
    }

    /// ステップの初めの状態に戻す．
    pub fn restore(&mut self) {
        let s = self.saved;
        (self.p, self.h, self.y, self.t, self.gamma, self.r, self.dir, self.stats, self.m_last, self.slope, self.gslope) = (s.p, s.h, s.y, s.t, s.gamma, s.r, s.dir, s.stats, s.m_last, s.slope, s.gslope);
    }

    /// 初めの値：枝の端のセルの圧力の平均と，最初の枝の端のセルの気体．
    pub fn init(&mut self, pipes: &[Pipe], gas: &Gas, real: &Option<RealGas>) -> Result<(), ThermoFail> {
        let mut ps = 0.0;
        for b in &self.branches {
            ps += end_cell(&pipes[b.pipe], b.left).p;
        }
        self.p = ps / self.branches.len() as f64;
        let b = self.branches[0];
        let c = end_cell(&pipes[b.pipe], b.left);
        let t = pipes[b.pipe].temperature(if b.left { 0 } else { pipes[b.pipe].n() - 1 });
        self.y = c.y;
        let (h, g, r) = gas_at(gas, real, t, c.rho, &c.y, &mut self.warm)?;
        self.h = h;
        self.t = t;
        self.gamma = g;
        self.r = r;
        Ok(())
    }

    /// 合流部を解き，枝ごとの管端の解を管に渡す（S-06 の手順 3）．求まらなければ `Err`．
    pub fn solve(&mut self, pipes: &mut [Pipe], gas: &Gas, real: &Option<RealGas>) -> Result<(), Error> {
        let nb = self.branches.len();
        // 区間：枝の端のセルの圧力の最小の 1/2 と最大の 2 倍．符号が変わらなければ広げる
        let (mut pmin, mut pmax) = (f64::INFINITY, 0.0_f64);
        for b in &self.branches {
            let p = end_cell(&pipes[b.pipe], b.left).p;
            pmin = pmin.min(p);
            pmax = pmax.max(p);
        }
        let (mut lo, mut hi) = (0.5 * pmin, 2.0 * pmax);
        let mut inner_total = 0u64;
        let mut ev = |p: f64, s: &mut Self| -> Result<Eval, Error> {
            let e = s.eval(p, pipes, gas, real)?;
            inner_total += e.inner as u64;
            Ok(e)
        };
        // 前の段の値の近くから区間を作る（速さのため）：前の値で評価し，根の側へ幅 1e-4 p から 4 倍ずつ広げて符号が変わる所を探す．
        // 広い区間 [pmin/2, 2 pmax] の外に出たら，広い区間から作る（下の形）
        let mut outer = 0u32;
        let mut near: Option<(f64, Eval, f64, Eval)> = None;
        if self.stats.solves > 0 && self.p > lo && self.p < hi {
            let e0 = ev(self.p, self)?;
            outer += 1;
            let up = e0.s > 0.0;
            // 2 つ目の試しの値は，前の解きの傾きで割線の 1 歩（傾きが使えなければ幅 1e-4 p）．広げる幅は，その 1 歩の大きさから
            let step = if self.slope < 0.0 && self.slope.is_finite() { (-e0.s / self.slope).abs() * 1.05 } else { 0.0 };
            let (mut pa, mut ea, mut d) = (self.p, e0, if step > 1e-12 * self.p && step < 1e-2 * self.p { step } else { 1e-4 * self.p });
            while ea.s != 0.0 {
                let pb = if up { pa + d } else { pa - d };
                if !(pb > lo && pb < hi) {
                    break;
                }
                let eb = ev(pb, self)?;
                outer += 1;
                if (eb.s > 0.0) != up || eb.s == 0.0 {
                    near = Some(if up { (pa, ea, pb, eb) } else { (pb, eb, pa, ea) });
                    break;
                }
                (pa, ea) = (pb, eb);
                d *= 4.0;
            }
            if ea.s == 0.0 && near.is_none() {
                near = Some((pa, ea, pa, ea));
            }
        }
        let (mut elo, mut ehi);
        if let Some((a, ea, b, eb)) = near {
            (lo, elo, hi, ehi) = (a, ea, b, eb);
        } else {
        elo = ev(lo, self)?;
        let mut k = 0;
        while elo.s <= 0.0 {
            lo *= 0.5;
            elo = ev(lo, self)?;
            k += 1;
            if k > 40 {
                return Err(Error::Junction("合流部の圧力の区間が見つからない"));
            }
        }
        ehi = ev(hi, self)?;
        k = 0;
        while ehi.s >= 0.0 {
            hi *= 2.0;
            ehi = ev(hi, self)?;
            k += 1;
            if k > 40 {
                return Err(Error::Junction("合流部の圧力の区間が見つからない"));
            }
        }
        // 前の段の値で区間を狭める
        outer += 2;
        if self.p > lo && self.p < hi {
            let e = ev(self.p, self)?;
            outer += 1;
            if e.s > 0.0 { (lo, elo) = (self.p, e) } else { (hi, ehi) = (self.p, e) }
        }
        }
        // 割線を始める区間の傾き（次の解きの 2 つ目の試しの値に使う）
        let slope_new = if hi > lo { (ehi.s - elo.s) / (hi - lo) } else { f64::NAN };
        // Illinois（挟み込みの割線法）．fl，fh は割線に使う値（片側に偏ったら半分にする）
        let (mut fl, mut fh) = (elo.s, ehi.s);
        let mut side = 0i32;
        let (p_best, best) = loop {
            if elo.s.abs() <= 1e-13 * elo.abs {
                break (lo, elo);
            }
            if ehi.s.abs() <= 1e-13 * ehi.abs {
                break (hi, ehi);
            }
            if hi - lo <= 1e-14 * hi {
                break if elo.s.abs() < ehi.s.abs() { (lo, elo) } else { (hi, ehi) };
            }
            if outer >= MAX_IT {
                return Err(Error::Junction("合流部の圧力が求まらない"));
            }
            let mut p = (lo * fh - hi * fl) / (fh - fl);
            if !(p > lo && p < hi) {
                p = 0.5 * (lo + hi);
            }
            let e = ev(p, self)?;
            outer += 1;
            if e.s > 0.0 {
                lo = p;
                elo = e;
                fl = e.s;
                if side == 1 {
                    fh *= 0.5;
                }
                side = 1;
            } else {
                hi = p;
                ehi = e;
                fh = e.s;
                if side == -1 {
                    fl *= 0.5;
                }
                side = -1;
            }
        };
        if best.limited {
            // 解そのものが，出る枝の容器の圧力が正でいられる限界に当たった
            return Err(Error::Junction("合流部の出る枝の容器の圧力が，解で正にならない"));
        }
        // 残差は，出る枝の流束を同じ比で縮めて 0 にする（出る流量の和が 0 なら縮めない）
        let mut res = best.res;
        let (mut m_in, mut m_out) = (0.0, 0.0);
        for &m in best.m.iter().take(nb) {
            if m > 0.0 { m_in += m } else { m_out -= m }
        }
        if m_out > 0.0 {
            let c = m_in / m_out;
            for j in 0..nb {
                if best.m[j] <= 0.0 {
                    if let Some(r) = res[j].as_mut() {
                        r.flux.m *= c;
                        r.flux.e *= c;
                        for y in r.flux.y.iter_mut() {
                            *y *= c;
                        }
                    }
                }
            }
        }
        let mut flips = false;
        for (j, b) in self.branches.iter().enumerate() {
            let r = res[j].expect("枝の解");
            pipes[b.pipe].set_end_override(b.left, r);
            let d = best.m[j] > 0.0;
            if self.stats.solves > 0 && d != self.dir[j] {
                flips = true;
            }
            self.dir[j] = d;
        }
        if slope_new < 0.0 && slope_new.is_finite() {
            self.slope = slope_new;
        }
        self.p = p_best;
        self.h = best.h;
        self.y = best.y;
        self.t = best.t;
        self.gamma = best.gamma;
        self.r = best.r;
        let st = &mut self.stats;
        st.solves += 1;
        st.outer += outer as u64;
        st.inner += inner_total;
        st.max_outer = st.max_outer.max(outer);
        let b = match outer { 0..=2 => 0, 3..=5 => 1, 6..=10 => 2, 11..=20 => 3, 21..=50 => 4, _ => 5 };
        st.hist[b] += 1;
        if flips {
            st.flips += 1;
        }
        Ok(())
    }

    /// ある $p_J$ での $\sum_j \dot m_j$（S-06 の手順 3 の 2）．
    fn eval(&mut self, p: f64, pipes: &[Pipe], gas: &Gas, real: &Option<RealGas>) -> Result<Eval, Error> {
        let nb = self.branches.len();
        let mut ev = Eval { s: 0.0, abs: 0.0, res: [None; MAX_BRANCH], m: [0.0; MAX_BRANCH], h: self.h, y: self.y, t: self.t, gamma: self.gamma, r: self.r, inner: 0, limited: false };
        let mut gs_new = self.gslope;
        let area = |b: &Branch| pipes[b.pipe].end_flux_value(b.left).1;
        let mdot = |b: &Branch, r: &EndResult| if b.left { -area(b) * r.flux.m } else { area(b) * r.flux.m };
        // 1．静圧 p の容器として解く．入る枝が決まる
        let (mut m_in, mut e_in) = (0.0, 0.0);
        let mut y_in = [0.0; NY];
        let mut incoming = [false; MAX_BRANCH];
        let mut dyn_ = [0.0; MAX_BRANCH];
        for (j, b) in self.branches.iter().enumerate() {
            let e = EndConfig { psi: 1.0, p0: p, t0: self.t, y0: self.y };
            let r = pipes[b.pipe].end_trial(b.left, &e, self.gamma, self.r, self.h)?;
            let m = mdot(b, &r);
            if m > 0.0 {
                incoming[j] = true;
                ev.m[j] = m;
                ev.res[j] = Some(r);
                let a = area(b);
                let sg = if b.left { -a } else { a };
                m_in += m;
                e_in += sg * r.flux.e;
                for k in 0..NY {
                    y_in[k] += sg * r.flux.y[k];
                }
                dyn_[j] = 0.5 * r.bnd.rho * r.bnd.u * r.bnd.u;
            }
        }
        // 2．E-J04：入る流れの混合．3．合流部の気体の凍結した値（Q-05）
        if m_in > 0.0 {
            ev.h = e_in / m_in; // E-J04
            for k in 0..NY {
                ev.y[k] = y_in[k] / m_in;
            }
            let (t, g, r) = temperature_h(gas, real, p, ev.h, &ev.y, self.t, &mut self.warm).map_err(|_| Error::Junction("合流部の温度が求まらない"))?;
            ev.t = t;
            ev.gamma = g;
            ev.r = r;
        }
        // 4．出る枝：m = m_end(p + D(m)) を [m_end(p + D_max), 0] で解く
        let d_max = if m_in > 0.0 { (0..nb).filter(|&i| incoming[i]).map(|i| ev.m[i] * dyn_[i]).sum::<f64>() / m_in } else { 0.0 };
        let cth = self.cfg.c_theta;
        let mut max_inner = 0u32;
        for (j, b) in self.branches.iter().enumerate() {
            if incoming[j] {
                continue;
            }
            let aj = area(b);
            // E-J01，E-J02，E-J05：出る流量 m（負）のときの加える項
            let d_of = |m: f64| -> f64 {
                if m_in <= 0.0 || m >= 0.0 {
                    return 0.0;
                }
                let mut s = 0.0;
                for (i, bi) in self.branches.iter().enumerate() {
                    if !incoming[i] {
                        continue;
                    }
                    let ai = area(bi);
                    let r = -m * ai / (ev.m[i] * aj); // E-J01
                    let mut th = (bi.phi - b.phi).abs() % (2.0 * std::f64::consts::PI);
                    if th > std::f64::consts::PI {
                        th = 2.0 * std::f64::consts::PI - th;
                    }
                    let k = 1.0 + r * r - 2.0 * r * (cth * (std::f64::consts::PI - th)).cos();
                    let dp0 = k * dyn_[i]; // E-J02
                    s += ev.m[i] * (dyn_[i] - dp0); // E-J05（損失係数が 1 を超える損失もそのまま入れる．下限を置かない）
                }
                s / m_in
            };
            let solve_at = |p0: f64| -> Result<(f64, EndResult), Error> {
                let e = EndConfig { psi: 1.0, p0, t0: ev.t, y0: ev.y };
                let r = pipes[b.pipe].end_trial(b.left, &e, ev.gamma, ev.r, ev.h)?;
                Ok((mdot(b, &r), r))
            };
            let (m0, r0) = solve_at(p)?;
            if m0 >= 0.0 || m_in <= 0.0 {
                // 流れが止まっている（m0 = 0）か，入る流れが無い（D = 0）
                ev.m[j] = m0.min(0.0);
                ev.res[j] = Some(r0);
                continue;
            }
            // g(m) = m − m_end(p + D(m))：g(a) ≤ 0，g(0) = −m0 > 0（g は m について増える）
            let g = |m: f64| -> Result<(f64, f64, EndResult), Error> {
                let (me, r) = solve_at(p + d_of(m))?;
                Ok((m - me, me, r))
            };
            // 前の評価の流量の近くから区間を作る（速さのため）：前の値で評価し，根の側へ幅 1e-4 |m| から 4 倍ずつ広げて符号が変わる所を探す．
            // 容器の圧力が正でない所や，管端が求まらない所に出たら，下の作り方（下端から）にする
            let mut warm: Option<(f64, f64, f64, f64)> = None;
            let mp = self.m_last[j];
            if mp < 0.0 && mp.is_finite() && p + d_of(mp) > 0.0 {
                if let Ok((g0, me0, r0)) = g(mp) {
                    if g0 == 0.0 {
                        ev.m[j] = me0;
                        ev.res[j] = Some(r0);
                        continue;
                    }
                    let up = g0 < 0.0;
                    // 2 つ目の試しの値は，前の傾きで割線の 1 歩（使えなければ幅 1e-4 |m|）
                    let gs = self.gslope[j];
                    let step = if gs > 0.0 && gs.is_finite() { (g0 / gs).abs() * 1.05 } else { 0.0 };
                    let (mut x, mut gx, mut d) = (mp, g0, if step > 1e-12 * mp.abs() && step < 0.5 * mp.abs() { step } else { 1e-4 * mp.abs() });
                    for _ in 0..40 {
                        let y = if up { x + d } else { x - d };
                        if up && y >= 0.0 {
                            warm = Some((x, gx, 0.0, -m0));
                            break;
                        }
                        let py = p + d_of(y);
                        if py.is_nan() || py <= 0.0 {
                            break;
                        }
                        let Ok((gy, _, _)) = g(y) else { break };
                        if (gy >= 0.0) == up {
                            warm = Some(if up { (x, gx, y, gy) } else { (y, gy, x, gx) });
                            break;
                        }
                        (x, gx, d) = (y, gy, d * 4.0);
                    }
                }
            }
            let (mut a, ga0, c0, gc0) = if let Some(w) = warm {
                w
            } else {
            // 区間の下端：m_end(p + D_max)（D ≤ D_max なので，根はこれと 0 の間）．下端で容器の圧力 p + D(m) が正でなければ，
            // 正になる所まで 0 の側へ二分で縮める（m = 0 では D = 0 で正．利用者の指摘：下端の評価だけで誤って止めない）
            let (mut a, _) = solve_at(p + d_max)?;
            let mut shrunk = false;
            if p + d_of(a) <= 0.0 {
                shrunk = true;
                let (mut bad, mut good) = (a, 0.0_f64);
                for _ in 0..80 {
                    let mid = 0.5 * (bad + good);
                    if p + d_of(mid) > 0.0 { good = mid } else { bad = mid }
                }
                a = good;
                if p + d_of(a) <= 0.0 || (p + d_of(a)).is_nan() {
                    return Err(Error::Junction("合流部の出る枝の容器の圧力が正にならない"));
                }
            }
            // 下端で枝の管端の状態が求まらない（温度の逆算の範囲を出る）ときも，求まる所まで 0 の側へ二分で縮める（S-06．根そのものが求まらないときだけ誤り）
            let mut ga_res = g(a);
            if ga_res.is_err() {
                shrunk = true;
                let (mut bad, mut good) = (a, 0.0_f64);
                for _ in 0..60 {
                    let mid = 0.5 * (bad + good);
                    if g(mid).is_ok() { good = mid } else { bad = mid }
                }
                a = good;
                ga_res = g(a);
            }
            let (ga0, me_a, ra) = ga_res?;
            if ga0 > 0.0 && shrunk {
                // この p_J では，容器の圧力が正でいられる範囲に根が無い：流量を限界に置いて和を求め，外側の挟み込みは続ける
                ev.m[j] = a;
                ev.res[j] = Some(ra);
                ev.limited = true;
                continue;
            }
            if ga0 >= 0.0 {
                // 縮めていない下端（D(a) = D_max の丸めの範囲）が根
                ev.m[j] = me_a;
                ev.res[j] = Some(ra);
                continue;
            }
            (a, ga0, 0.0, -m0)
            };
            let mut ga = ga0;
            let (mut c, mut gc) = (c0, gc0);
            if c > a && (gc - ga) / (c - a) > 0.0 {
                gs_new[j] = (gc - ga) / (c - a);
            }
            let mut it = 0;
            let mut side = 0i32;
            let best = loop {
                it += 1;
                if it > MAX_IT {
                    return Err(Error::Junction("合流部の出る枝の流量が求まらない"));
                }
                let mut m = (a * gc - c * ga) / (gc - ga);
                if !(m > a && m < c) {
                    m = 0.5 * (a + c);
                }
                let (gm, me, r) = g(m)?;
                // 止める条件：残差が流量の 1e-14，または区間が流量の 1e-15．値は m_end（管端の解と同じ）を使う
                if gm.abs() <= 1e-14 * m.abs() || (c - a) <= 1e-15 * a.abs() {
                    break (me, r);
                }
                if gm < 0.0 {
                    a = m;
                    ga = gm;
                    if side == -1 {
                        gc *= 0.5;
                    }
                    side = -1;
                } else {
                    c = m;
                    gc = gm;
                    if side == 1 {
                        ga *= 0.5;
                    }
                    side = 1;
                }
            };
            ev.inner += it;
            max_inner = max_inner.max(it);
            ev.m[j] = best.0;
            ev.res[j] = Some(best.1);
        }
        self.stats.max_inner = self.stats.max_inner.max(max_inner);
        for j in 0..nb {
            ev.s += ev.m[j]; // E-J03
            ev.abs += ev.m[j].abs();
        }
        self.m_last = ev.m;
        self.gslope = gs_new;
        Ok(ev)
    }
}

fn end_cell(p: &Pipe, left: bool) -> crate::flux::Prim {
    p.prim(if left { 0 } else { p.n() - 1 })
}

/// 温度と密度からの比 enthalpy，凍結した比熱比と気体定数．
fn gas_at(gas: &Gas, real: &Option<RealGas>, t: f64, rho: f64, y: &[f64; NY], warm: &mut Warm) -> Result<(f64, f64, f64), ThermoFail> {
    match real {
        None => Ok((gas.cp() * t, gas.gamma, gas.r)),
        Some(rg) => {
            let pr = rg.props(t, rho, y, warm)?;
            Ok((pr.e + pr.r * t, (pr.cv + pr.r) / pr.cv, pr.r))
        }
    }
}

/// 比 enthalpy と圧力からの温度（凍結した $c_p$ を傾きにした Newton 法）と，凍結した比熱比と気体定数．
fn temperature_h(gas: &Gas, real: &Option<RealGas>, p: f64, h: f64, y: &[f64; NY], guess: f64, warm: &mut Warm) -> Result<(f64, f64, f64), ThermoFail> {
    match real {
        None => Ok((h / gas.cp(), gas.gamma, gas.r)),
        Some(rg) => {
            let mut t = guess;
            let mut r = 288.0;
            for _ in 0..60 {
                let pr = rg.props(t, p / (r * t), y, warm)?;
                r = pr.r;
                let f = pr.e + pr.r * t - h;
                let dt = f / (pr.cv + pr.r);
                t -= dt;
                if !(200.0..=4000.0).contains(&t) {
                    return Err(ThermoFail::OutOfRange);
                }
                if dt.abs() <= 1e-12 * t {
                    return Ok((t, (pr.cv + pr.r) / pr.cv, pr.r));
                }
            }
            Err(ThermoFail::OutOfRange)
        }
    }
}

//! 筒内の気体（段階 3a．仕様 S-08）．`docs/model/eq-zone.md` の E-Z01〜E-Z05，E-Z07〜E-Z10，E-Z12，E-Z13．
//!
//! 状態量は，ゾーンごとの質量と成分の質量，筒内の全内部エネルギー $U = U_u + U_b$，未燃部のエントロピー $S_u$（2 ゾーンのときだけ）．
//! $U$ の右辺は $-p\,dV/dt$ ＋ 弁を通る全 enthalpy（＋ 熱）なので，ゾーンの体積の分け方によらず全エネルギーが丸めの範囲で保存する．
//! 2 ゾーンのとき，共通の圧力 $p$ は状態量から代数的に求める（$S_u$ と $p$ から $T_u$，$U - U_u$ から $T_b$，$V_u + V_b = V$）．

use crate::engine::{Geometry, Valve};
use crate::gas::Gas;
use crate::thermo::{RealGas, ThermoFail, Warm};
use crate::NY;

/// 気筒の設定．
#[derive(Clone, Debug)]
pub struct CylinderConfig {
    pub name: String,
    pub geom: Geometry,
    /// 気筒の位相 $\Delta_n$ [rad]（E-K03．$\theta_n = \theta - \Delta_n$）
    pub offset: f64,
    pub intake: Valve,
    pub exhaust: Valve,
}

/// 既燃部の初めの状態（テストで初めから 2 ゾーンを置くとき）．
#[derive(Clone, Copy, Debug)]
pub struct BurnedInit {
    /// 既燃部の質量の割合，温度，組成
    pub fraction: f64,
    pub t: f64,
    pub y: [f64; NY],
}

/// 気筒の初めの状態（未燃部．圧力は 2 つのゾーンで共通）．
#[derive(Clone, Copy, Debug)]
pub struct CylinderInit {
    pub p: f64,
    pub t: f64,
    pub y: [f64; NY],
    pub burned: Option<BurnedInit>,
}

/// 状態量の並び：0 未燃部の質量，1 既燃部の質量，2 全内部エネルギー，3 未燃部のエントロピー，4.. 未燃部の成分の質量，4 + NY.. 既燃部の成分の質量．
pub(crate) const NQC: usize = 4 + 2 * NY;
pub(crate) const MU: usize = 0;
pub(crate) const MB: usize = 1;
pub(crate) const UU: usize = 2;
pub(crate) const SU: usize = 3;
pub(crate) const YU: usize = 4;
pub(crate) const YB: usize = 4 + NY;

/// 気筒の原始の量（その段の値）．
#[derive(Clone, Copy, Debug, Default)]
pub struct CylinderState {
    /// 圧力，体積，体積の時間微分
    pub p: f64,
    pub v: f64,
    pub dvdt: f64,
    /// 2 ゾーンか
    pub two: bool,
    /// 未燃部（1 ゾーンなら筒内）の温度，密度，体積，比内部エネルギー，組成
    pub t_u: f64,
    pub rho_u: f64,
    pub v_u: f64,
    pub e_u: f64,
    pub y_u: [f64; NY],
    /// 既燃部の温度と体積（1 ゾーンなら 0）
    pub t_b: f64,
    pub v_b: f64,
    /// 弁から見た容器の値：比全 enthalpy（流速を持たないので比 enthalpy），凍結した比熱比と気体定数
    pub h: f64,
    pub gamma: f64,
    pub r: f64,
    /// 2 ゾーンの圧力を求めた反復の回数
    pub iters: u32,
}

/// 1 サイクルの記録（S-08 の手順 8）．
#[derive(Clone, Copy, Debug, Default)]
pub struct CycleRecord {
    pub cycle: u64,
    /// 内部エネルギーの増分，仕事 $\int p\,dV$，弁を通って入った全 enthalpy，壁への熱（S-08 では 0）
    pub du: f64,
    pub work: f64,
    pub h_valves: f64,
    pub q_wall: f64,
    /// 第一法則の残差 $\Delta U - (-W + H + Q)$
    pub residual: f64,
    /// 吸気弁が閉じた時点の筒内の質量と，既燃ガスの割合（E-Z13）
    pub m_ivc: f64,
    pub xb_ivc: f64,
    /// 吸気弁から入った質量（正味）
    pub m_intake: f64,
}

/// 積算（段の重みで）．
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Acc {
    pub work: f64,
    pub hv: f64,
    pub m_intake: f64,
    pub u_start: f64,
    pub cycle: i64,
    pub m_ivc: f64,
    pub xb_ivc: f64,
}

pub struct Cylinder {
    pub cfg: CylinderConfig,
    pub(crate) q: [f64; NQC],
    pub(crate) q0: [f64; NQC],
    pub(crate) k: [f64; NQC],
    pub(crate) st: CylinderState,
    pub(crate) acc: Acc,
    pub(crate) acc0: Acc,
    pub(crate) last: Option<CycleRecord>,
    pub(crate) last0: Option<CycleRecord>,
    /// 仕事 $\int p\,dV$ の積算（作ってから．段の重みで），ステップの初めの値
    pub(crate) work_sum: f64,
    pub(crate) work_sum0: f64,
    /// ステップの初めの状態量（途中で止めたときに戻す．段の中で 1 ゾーンに混ぜると q0 も変わるので別に持つ）
    pub(crate) saved: [f64; NQC],
    pub(crate) saved_st: CylinderState,
    warm_u: Warm,
    warm_b: Warm,
}

/// 比熱が一定の気体の比エントロピー（定数を除く）．
fn s_ideal(g: &Gas, t: f64, rho: f64) -> f64 {
    g.cv() * t.ln() - g.r * rho.ln()
}

impl Cylinder {
    /// 気筒のクランク角 $\theta_n$ での初めの状態から作る．
    pub fn new(cfg: CylinderConfig, init: &CylinderInit, th_n: f64, gas: &Gas, real: &Option<RealGas>) -> Result<Self, ThermoFail> {
        stub!();
        let v = cfg.geom.volume(th_n);
        let mut c = Cylinder { cfg, q: [0.0; NQC], q0: [0.0; NQC], k: [0.0; NQC], st: CylinderState::default(), acc: Acc::default(), acc0: Acc::default(), last: None, last0: None, work_sum: 0.0, work_sum0: 0.0, saved: [0.0; NQC], saved_st: CylinderState::default(), warm_u: Warm::default(), warm_b: Warm::default() };
        // 圧力と温度からの密度，比内部エネルギー，比エントロピー
        let state = |t: f64, y: &[f64; NY], w: &mut Warm| -> Result<(f64, f64, f64), ThermoFail> {
            match real {
                None => {
                    let rho = init.p / (gas.r * t);
                    Ok((rho, gas.cv() * t, s_ideal(gas, t, rho)))
                }
                Some(rg) => {
                    let mut rho = init.p / (rg.r_air() * t);
                    for _ in 0..50 {
                        rho = init.p / (rg.props(t, rho, y, w)?.r * t);
                    }
                    let pr = rg.props(t, rho, y, w)?;
                    Ok((rho, pr.e, rg.entropy(t, rho, y, w)?))
                }
            }
        };
        let (rho_u, e_u, s_u) = state(init.t, &init.y, &mut c.warm_u)?;
        match init.burned {
            None => {
                let m = rho_u * v;
                c.q[MU] = m;
                c.q[UU] = m * e_u;
                for k in 0..NY {
                    c.q[YU + k] = m * init.y[k];
                }
            }
            Some(b) => {
                let (rho_b, e_b, _) = state(b.t, &b.y, &mut c.warm_b)?;
                let m = v / ((1.0 - b.fraction) / rho_u + b.fraction / rho_b);
                let (mu, mb) = ((1.0 - b.fraction) * m, b.fraction * m);
                c.q[MU] = mu;
                c.q[MB] = mb;
                c.q[UU] = mu * e_u + mb * e_b;
                c.q[SU] = mu * s_u;
                for k in 0..NY {
                    c.q[YU + k] = mu * init.y[k];
                    c.q[YB + k] = mb * b.y[k];
                }
                c.st.two = true;
            }
        }
        c.st.t_u = init.t;
        c.st.p = init.p;
        c.st.t_b = init.burned.map(|b| b.t).unwrap_or(0.0);
        Ok(c)
    }

    /// 2 ゾーンなら 1 ゾーンに混ぜる（質量，内部エネルギー，成分を保存．状態量の線形の和なので，段の初めの値 q0 にも同じことをする）．
    pub(crate) fn merge(&mut self) {
        if !self.st.two {
            return;
        }
        for q in [&mut self.q, &mut self.q0, &mut self.k] {
            q[MU] += q[MB];
            q[MB] = 0.0;
            q[SU] = 0.0;
            for k in 0..NY {
                q[YU + k] += q[YB + k];
                q[YB + k] = 0.0;
            }
        }
        self.st.two = false;
    }

    /// その段の原始の量（E-Z07〜E-Z10，E-Z12）．`th_n` は気筒のクランク角，`omega` は角速度．
    pub(crate) fn state(&mut self, th_n: f64, omega: f64, gas: &Gas, real: &Option<RealGas>) -> Result<(), ThermoFail> {
        let g = &self.cfg.geom;
        let (v, dvdt) = (g.volume(th_n), g.dvdth(th_n) * omega);
        // 片方のゾーンがごく小さければ 1 ゾーンに混ぜる（S-08 の手順 5 の 8）
        if self.st.two {
            let m = self.q[MU] + self.q[MB];
            if self.q[MU] < 1e-12 * m || self.q[MB] < 1e-12 * m {
                self.merge();
            }
        }
        let mut st = CylinderState { v, dvdt, two: self.st.two, ..self.st };
        if !st.two {
            let m = self.q[MU];
            if !(m > 0.0 && m.is_finite()) {
                return Err(ThermoFail::OutOfRange);
            }
            let rho = m / v;
            let e = self.q[UU] / m;
            let y: [f64; NY] = std::array::from_fn(|k| self.q[YU + k] / m);
            let (t, r, gamma) = match real {
                None => (gas.temperature(e), gas.r, gas.gamma),
                Some(rg) => {
                    let (t, pr) = rg.temperature(rho, e, &y, self.st.t_u, &mut self.warm_u)?; // E-Z10
                    (t, pr.r, (pr.cv + pr.r) / pr.cv)
                }
            };
            let p = rho * r * t; // E-Z08
            if !(p > 0.0 && p.is_finite()) {
                return Err(ThermoFail::OutOfRange);
            }
            st.p = p;
            st.t_u = t;
            st.rho_u = rho;
            st.v_u = v;
            st.e_u = e;
            st.y_u = y;
            st.t_b = 0.0;
            st.v_b = 0.0;
            st.h = e + p / rho; // E-Z12
            st.gamma = gamma;
            st.r = r;
            st.iters = 0;
        } else {
            self.two_zone(&mut st, gas, real)?;
        }
        self.st = st;
        Ok(())
    }

    /// 2 ゾーン：$p$ の 1 変数の方程式 $F(p) = p_b(p) - p = 0$ を挟み込みの割線法で解く．$F$ は $p$ について減る．
    fn two_zone(&mut self, st: &mut CylinderState, gas: &Gas, real: &Option<RealGas>) -> Result<(), ThermoFail> {
        let (mu, mb, u, su) = (self.q[MU], self.q[MB], self.q[UU], self.q[SU]);
        let yu: [f64; NY] = std::array::from_fn(|k| self.q[YU + k] / mu);
        let yb: [f64; NY] = std::array::from_fn(|k| self.q[YB + k] / mb);
        let s_target = su / mu;
        let v = st.v;
        let (mut wu, mut wb) = (self.warm_u, self.warm_b);
        let (tu0, tb0) = (self.st.t_u, self.st.t_b);
        // ある p での (F, T_u, ρ_u, e_u, T_b, ρ_b)．V_b ≤ 0 なら F = +∞（p を上げる），T_b が区間の外なら F = −∞（p を下げる）
        let mut eval = |p: f64| -> (f64, [f64; 5]) {
            // 未燃部：s_u(T_u, ρ_u) = S_u/m_u，ρ_u = p/(R_u T_u)
            let zu = match real {
                None => {
                    let cp = gas.cp();
                    let t = ((s_target + gas.r * (p / gas.r).ln()) / cp).exp();
                    Some((t, p / (gas.r * t), gas.cv() * t))
                }
                Some(rg) => {
                    let mut t = tu0.max(250.0);
                    let mut out = None;
                    for _ in 0..60 {
                        let mut rho = p / (rg.r_air() * t);
                        let mut pr = None;
                        for _ in 0..6 {
                            match rg.props(t, rho, &yu, &mut wu) {
                                Ok(x) => {
                                    rho = p / (x.r * t);
                                    pr = Some(x);
                                }
                                Err(_) => break,
                            }
                        }
                        let Some(pr) = pr else { break };
                        let Ok(s) = rg.entropy(t, rho, &yu, &mut wu) else { break };
                        let dt = (s - s_target) / ((pr.cv + pr.r) / t);
                        let tn = (t - dt).clamp(200.0, 4000.0);
                        if (tn - t).abs() <= 1e-13 * t {
                            out = Some((t, rho, pr.e));
                            break;
                        }
                        t = tn;
                    }
                    out
                }
            };
            let Some((tu, rhou, eu)) = zu else { return (f64::NEG_INFINITY, [0.0; 5]) };
            let vb = v - mu / rhou;
            if vb <= 0.0 {
                return (f64::INFINITY, [0.0; 5]);
            }
            let rhob = mb / vb;
            let eb = (u - mu * eu) / mb;
            let (tb, rb) = match real {
                None => (gas.temperature(eb), gas.r),
                Some(rg) => match rg.temperature(rhob, eb, &yb, tb0, &mut wb) {
                    Ok((t, pr)) => (t, pr.r),
                    Err(_) => return (f64::NEG_INFINITY, [0.0; 5]),
                },
            };
            if tb.is_nan() || tb <= 0.0 {
                return (f64::NEG_INFINITY, [0.0; 5]);
            }
            (rhob * rb * tb - p, [tu, rhou, eu, tb, rhob])
        };
        // 区間を作る（前の段の p から）
        let p0 = if self.st.p > 0.0 { self.st.p } else { 1e5 };
        let (mut lo, mut hi) = (p0, p0);
        let (mut flo, mut xlo) = eval(lo);
        let (mut fhi, mut xhi) = (flo, xlo);
        let mut n = 0;
        while flo <= 0.0 {
            lo /= 1.3;
            (flo, xlo) = eval(lo);
            n += 1;
            if n > 80 {
                return Err(ThermoFail::OutOfRange);
            }
        }
        while fhi >= 0.0 {
            hi *= 1.3;
            (fhi, xhi) = eval(hi);
            n += 1;
            if n > 160 {
                return Err(ThermoFail::OutOfRange);
            }
        }
        let (mut fl, mut fh) = (flo, fhi);
        let mut side = 0;
        let mut it = 0u32;
        let (p, x) = loop {
            it += 1;
            if flo.is_finite() && flo.abs() <= 1e-13 * lo {
                break (lo, xlo);
            }
            if fhi.is_finite() && fhi.abs() <= 1e-13 * hi {
                break (hi, xhi);
            }
            if hi - lo <= 1e-14 * hi {
                break if flo.abs() < fhi.abs() { (lo, xlo) } else { (hi, xhi) };
            }
            if it > 200 {
                return Err(ThermoFail::OutOfRange);
            }
            let mut p = if fl.is_finite() && fh.is_finite() { (lo * fh - hi * fl) / (fh - fl) } else { 0.5 * (lo + hi) };
            if !(p > lo && p < hi) {
                p = 0.5 * (lo + hi);
            }
            let (f, xx) = eval(p);
            if f > 0.0 {
                (lo, flo, xlo, fl) = (p, f, xx, f);
                if side == 1 {
                    fh *= 0.5;
                }
                side = 1;
            } else {
                (hi, fhi, xhi, fh) = (p, f, xx, f);
                if side == -1 {
                    fl *= 0.5;
                }
                side = -1;
            }
        };
        let [tu, rhou, eu, tb, rhob] = x;
        self.warm_u = wu;
        self.warm_b = wb;
        st.p = p; // E-Z07
        st.t_u = tu;
        st.rho_u = rhou;
        st.v_u = mu / rhou; // E-Z08
        st.e_u = eu;
        st.y_u = yu;
        st.t_b = tb;
        st.v_b = mb / rhob; // E-Z09
        st.h = eu + p / rhou; // E-Z12
        let (gamma, r) = match real {
            None => (gas.gamma, gas.r),
            Some(rg) => {
                let pr = rg.props(tu, rhou, &yu, &mut self.warm_u)?;
                ((pr.cv + pr.r) / pr.cv, pr.r)
            }
        };
        st.gamma = gamma;
        st.r = r;
        st.iters = it;
        Ok(())
    }

    /// 既燃部の比エントロピー（テストで等エントロピーを確かめる）．2 ゾーンでなければ NaN．
    pub fn burned_entropy(&mut self, gas: &Gas, real: &Option<RealGas>) -> f64 {
        if !self.st.two {
            return f64::NAN;
        }
        let mb = self.q[MB];
        let yb: [f64; NY] = std::array::from_fn(|k| self.q[YB + k] / mb);
        let rho = mb / self.st.v_b;
        match real {
            None => s_ideal(gas, self.st.t_b, rho),
            Some(rg) => rg.entropy(self.st.t_b, rho, &yb, &mut self.warm_b).unwrap_or(f64::NAN),
        }
    }

    /// 筒内の質量，全内部エネルギー，成分の質量（2 つのゾーンの和）．
    pub fn totals(&self) -> (f64, f64, [f64; NY]) {
        (self.q[MU] + self.q[MB], self.q[UU], std::array::from_fn(|k| self.q[YU + k] + self.q[YB + k]))
    }

    /// その段の原始の量．
    pub fn state_now(&self) -> CylinderState {
        self.st
    }

    /// 作ってからの仕事 $\int p\,dV$ [J]（段の重みで積算）．
    pub fn work_total(&self) -> f64 {
        self.work_sum
    }

    /// 最後に終わったサイクルの記録．
    pub fn last_cycle(&self) -> Option<CycleRecord> {
        self.last
    }
}

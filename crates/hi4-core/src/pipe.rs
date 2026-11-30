//! 管 1 本の計算（`docs/model/eq-pipe.md` の E-P01〜E-P12．仕様 S-01）．
//!
//! 状態はセルごとの保存量（単位体積あたり）$\rho$，$\rho u$，$\rho E$，$\rho Y_k$ を量ごとの配列に持つ．
//! `step` の中ではヒープを確保しない．

use crate::end::{self, EndConfig, EndFail};
use crate::flux::{hllc, Flux, Prim};
use crate::gas::Gas;
use crate::wall::{self, Friction, Heat};
use crate::NY;

const NV: usize = 3 + NY;

/// 管の設定．
#[derive(Clone, Debug)]
pub struct PipeConfig {
    pub gas: Gas,
    /// セルの幅 $\Delta x_i$ [m]（$N$ 個）
    pub dx: Vec<f64>,
    /// 面の断面積 $A_{i+1/2}$ [m²]（$N+1$ 個．左の端から）
    pub area: Vec<f64>,
    /// セルの水力直径 $D$ [m]（$N$ 個）
    pub diam: Vec<f64>,
    /// CFL 数（E-P12．既定 0.5）
    pub cfl: f64,
    pub friction: Option<Friction>,
    pub heat: Option<Heat>,
    pub left: EndConfig,
    pub right: EndConfig,
    /// 勾配の制限関数（E-P10．既定は MC．S-01）
    pub limiter: Limiter,
}

/// 勾配の制限関数．
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Limiter {
    Minmod,
    VanAlbada,
    Mc,
}

impl PipeConfig {
    /// 一様な管（断面積と直径が一定，摩擦と熱なし，両端は閉端）．
    pub fn uniform(gas: Gas, n: usize, length: f64, d: f64) -> Self {
        let a = 0.25 * std::f64::consts::PI * d * d;
        PipeConfig {
            gas,
            dx: vec![length / n as f64; n],
            area: vec![a; n + 1],
            diam: vec![d; n],
            cfl: 0.5,
            friction: None,
            heat: None,
            left: EndConfig::closed(),
            right: EndConfig::closed(),
            limiter: Limiter::Mc,
        }
    }
}

/// 計算を止めた理由（リリースの作成でも返す）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Error {
    /// 密度か圧力が正でないか，有限でない値になった（状態は段の前に戻してある）
    NonPhysical { cell: usize, time: f64 },
    /// 管端の方程式が解けなかった（`left` は左の端か）
    End { left: bool, fail: EndFail, time: f64 },
    /// 設定が正しくない
    Config(&'static str),
}

/// 管端の反復の記録（S-02 の「測ること」）．
#[derive(Clone, Copy, Debug, Default)]
pub struct EndStats {
    pub solves: u64,
    pub iters: u64,
    pub max_iters: u32,
    /// 反復の回数の度数：0，1〜2，3〜5，6〜10，11〜20，21〜50
    pub hist: [u64; 6],
    /// 反復がいちばん多かった解：開口の比，$p_b^*/p_0$，区間の端を解にしたか
    pub worst: (f64, f64, bool),
}

pub struct Pipe {
    cfg: PipeConfig,
    n: usize,
    vol: Vec<f64>,
    init: [Vec<f64>; NV],
    q: [Vec<f64>; NV],
    q0: [Vec<f64>; NV],
    k: [Vec<f64>; NV],
    w: [Vec<f64>; NV],
    sl: [Vec<f64>; NV],
    f: Vec<Flux>,
    t: f64,
    steps: u64,
    last_dt: f64,
    pb: [f64; 2],
    stopped: Option<Error>,
    stats: EndStats,
    /// 管端から入った量の積算（質量，運動量（使わない），全エネルギー，成分）
    inflow: [f64; NV],
    inflow0: [f64; NV],
    /// その段の，壁から気体へ入る熱の和 [W]
    qwall: f64,
    /// 管端の状態（左，右．流速は管の正の向き）．端のセルの勾配に使う
    bnd: [Prim; 2],
}

#[inline]
fn limit(l: Limiter, a: f64, b: f64) -> f64 {
    match l {
        Limiter::Minmod => minmod(a, b),
        Limiter::VanAlbada => {
            if a * b <= 0.0 { 0.0 } else { a * b * (a + b) / (a * a + b * b) }
        }
        Limiter::Mc => {
            if a * b <= 0.0 { 0.0 } else { minmod(0.5 * (a + b), 2.0 * minmod(a, b)) }
        }
    }
}

#[inline]
fn minmod(a: f64, b: f64) -> f64 {
    if a * b <= 0.0 {
        0.0
    } else if a.abs() < b.abs() {
        a
    } else {
        b
    }
}

fn arr(n: usize) -> [Vec<f64>; NV] {
    std::array::from_fn(|_| vec![0.0; n])
}

impl Pipe {
    /// 設定と初めの状態（セルごとの原始変数）から作る．
    pub fn new(cfg: PipeConfig, init: &[Prim]) -> Result<Self, Error> {
        stub!();
        let n = cfg.dx.len();
        if n < 2 || cfg.area.len() != n + 1 || cfg.diam.len() != n || init.len() != n {
            return Err(Error::Config("セルの数と，面，直径，初めの状態の数が合わない"));
        }
        if !(cfg.cfl > 0.0 && cfg.cfl <= 1.0) {
            return Err(Error::Config("CFL 数は 0 より大きく 1 以下"));
        }
        // E-P01：セルの体積
        let vol: Vec<f64> = (0..n).map(|i| 0.5 * cfg.dx[i] * (cfg.area[i] + cfg.area[i + 1])).collect();
        let mut q = arr(n);
        for (i, w) in init.iter().enumerate() {
            if !(w.rho > 0.0 && w.p > 0.0 && w.rho.is_finite() && w.p.is_finite() && w.u.is_finite()) {
                return Err(Error::Config("初めの状態の密度と圧力は正で有限"));
            }
            let e = cfg.gas.energy(w.rho, w.p) + 0.5 * w.u * w.u;
            q[0][i] = w.rho;
            q[1][i] = w.rho * w.u;
            q[2][i] = w.rho * e;
            for k in 0..NY {
                q[3 + k][i] = w.rho * w.y[k];
            }
        }
        let pb = [init[0].p, init[n - 1].p];
        Ok(Pipe {
            n,
            vol,
            init: q.clone(),
            q0: arr(n),
            k: arr(n),
            w: arr(n),
            sl: arr(n),
            f: vec![Flux::default(); n + 1],
            q,
            t: 0.0,
            steps: 0,
            last_dt: 0.0,
            pb,
            stopped: None,
            stats: EndStats::default(),
            inflow: [0.0; NV],
            inflow0: [0.0; NV],
            qwall: 0.0,
            bnd: [init[0], init[n - 1]],
            cfg,
        })
    }

    pub fn n(&self) -> usize {
        self.n
    }
    pub fn time(&self) -> f64 {
        self.t
    }
    pub fn steps(&self) -> u64 {
        self.steps
    }
    pub fn last_dt(&self) -> f64 {
        self.last_dt
    }
    pub fn config(&self) -> &PipeConfig {
        &self.cfg
    }
    pub fn end_stats(&self) -> EndStats {
        self.stats
    }
    /// 管端から入った質量，全エネルギー（壁の熱を含む），成分の積算（運動量の欄は使わない）．保存の検査に使う．
    pub fn inflow(&self) -> [f64; NV] {
        self.inflow
    }
    pub fn volume(&self, i: usize) -> f64 {
        self.vol[i]
    }
    /// 管端の状態（`left` が真なら左．流速は管の正の向き）．
    pub fn boundary(&self, left: bool) -> Prim {
        self.bnd[if left { 0 } else { 1 }]
    }
    /// セルの中心の位置（左の端から）．
    pub fn x(&self, i: usize) -> f64 {
        self.cfg.dx[..i].iter().sum::<f64>() + 0.5 * self.cfg.dx[i]
    }

    /// セルの原始変数（E-P05〜E-P09）．
    pub fn prim(&self, i: usize) -> Prim {
        let rho = self.q[0][i];
        let u = self.q[1][i] / rho;
        let e = self.q[2][i] / rho - 0.5 * u * u;
        let mut y = [0.0; NY];
        for k in 0..NY {
            y[k] = self.q[3 + k][i] / rho;
        }
        Prim { rho, u, p: self.cfg.gas.pressure(rho, e), y }
    }

    /// 管の中の質量，全エネルギー，成分の質量の和（保存の検査）．
    pub fn totals(&self) -> [f64; NV] {
        std::array::from_fn(|v| (0..self.n).map(|i| self.q[v][i] * self.vol[i]).sum())
    }

    /// 管端の容器を変える（E-E01 の開口の比，容器の圧力と温度）．
    pub fn set_input(&mut self, left: EndConfig, right: EndConfig) {
        self.cfg.left = left;
        self.cfg.right = right;
    }

    /// 初めの状態に戻す．
    pub fn reset(&mut self) {
        for v in 0..NV {
            self.q[v].copy_from_slice(&self.init[v]);
        }
        self.t = 0.0;
        self.steps = 0;
        self.stopped = None;
        self.stats = EndStats::default();
        self.inflow = [0.0; NV];
    }

    /// 原始変数の写しを `out` に書く（`out` の長さは $N$）．
    pub fn snapshot(&self, out: &mut [Prim]) {
        for (i, o) in out.iter_mut().enumerate().take(self.n) {
            *o = self.prim(i);
        }
    }

    fn primitives(&mut self) {
        let g = self.cfg.gas;
        for i in 0..self.n {
            let rho = self.q[0][i];
            let u = self.q[1][i] / rho; // E-P06
            let e = self.q[2][i] / rho - 0.5 * u * u; // E-P07，E-P09
            self.w[0][i] = rho; // E-P05
            self.w[1][i] = u;
            self.w[2][i] = g.pressure(rho, e); // E-H03
            for k in 0..NY {
                self.w[3 + k][i] = self.q[3 + k][i] / rho; // E-P08
            }
        }
    }

    /// E-P12：時間の刻み．
    fn dt(&self) -> f64 {
        let g = self.cfg.gas;
        let mut m = f64::INFINITY;
        for i in 0..self.n {
            let a = g.sound(self.w[0][i], self.w[2][i]);
            m = m.min(self.cfg.dx[i] / (self.w[1][i].abs() + a));
        }
        self.cfg.cfl * m
    }

    #[inline]
    fn cell(&self, i: usize) -> Prim {
        let mut y = [0.0; NY];
        for k in 0..NY {
            y[k] = self.w[3 + k][i];
        }
        Prim { rho: self.w[0][i], u: self.w[1][i], p: self.w[2][i], y }
    }

    /// E-P10：勾配（不等間隔の格子．基底の 4 成分は共通の制限の係数）．端のセルは，管端の状態を隣として使う．
    fn slopes(&mut self) {
        let n = self.n;
        let lim = self.cfg.limiter;
        // 内側のセル（分岐の無い速い道）
        for i in 1..n - 1 {
            let hm = 0.5 * (self.cfg.dx[i - 1] + self.cfg.dx[i]);
            let hp = 0.5 * (self.cfg.dx[i] + self.cfg.dx[i + 1]);
            self.slope_cell(i, lim, hm, hp, |w, v| (w[v][i - 1], w[v][i + 1]));
        }
        // 端のセル：管端の状態を，面までの距離で隣として使う
        let b = self.bnd;
        let bv = |p: &Prim, v: usize| match v {
            0 => p.rho,
            1 => p.u,
            2 => p.p,
            _ => p.y[v - 3],
        };
        let (d0, dn) = (self.cfg.dx[0], self.cfg.dx[n - 1]);
        self.slope_cell(0, lim, 0.5 * d0, 0.5 * (d0 + self.cfg.dx[1]), |w, v| (bv(&b[0], v), w[v][1]));
        self.slope_cell(n - 1, lim, 0.5 * (self.cfg.dx[n - 2] + dn), 0.5 * dn, |w, v| (w[v][n - 2], bv(&b[1], v)));
    }

    #[inline(always)]
    fn slope_cell(&mut self, i: usize, lim: Limiter, hm: f64, hp: f64, nb: impl Fn(&[Vec<f64>; NV], usize) -> (f64, f64)) {
        for v in 0..3 {
            let (wl, wr) = nb(&self.w, v);
            let c = self.w[v][i];
            self.sl[v][i] = limit(lim, (c - wl) / hm, (wr - c) / hp);
        }
        let mut theta = 1.0_f64;
        let mut cs = [0.0; NY];
        for (k, ck) in cs.iter_mut().enumerate() {
            let v = 3 + k;
            let (wl, wr) = nb(&self.w, v);
            let c0 = self.w[v][i];
            let (sm, sp) = ((c0 - wl) / hm, (wr - c0) / hp);
            let c = 0.5 * (sm + sp);
            if c != 0.0 {
                theta = theta.min((limit(lim, sm, sp) / c).clamp(0.0, 1.0));
            }
            *ck = c;
        }
        for (k, c) in cs.iter().enumerate() {
            self.sl[3 + k][i] = theta * c;
        }
    }

    #[inline]
    fn face(&self, i: usize, side: f64) -> Prim {
        let h = 0.5 * side * self.cfg.dx[i];
        let mut y = [0.0; NY];
        for k in 0..NY {
            y[k] = self.w[3 + k][i] + h * self.sl[3 + k][i];
        }
        let w = Prim { rho: self.w[0][i] + h * self.sl[0][i], u: self.w[1][i] + h * self.sl[1][i], p: self.w[2][i] + h * self.sl[2][i], y };
        if w.rho > 0.0 && w.p > 0.0 { w } else { self.cell(i) }
    }

    fn end_flux(&mut self, left: bool) -> Result<Flux, Error> {
        let (i, ec, slot) = if left { (0, self.cfg.left, 0) } else { (self.n - 1, self.cfg.right, 1) };
        // 管端の方程式に渡すのは，端のセルの値を面まで外挿した値（勾配は内側の 2 つの差を制限したもの）．正でなければセルの値
        let mut c = self.cell(i);
        let (i1, i2, h) = if left { (1, 2, -0.5 * self.cfg.dx[0]) } else { (self.n - 2, self.n - 3, 0.5 * self.cfg.dx[self.n - 1]) };
        if self.n >= 3 {
            let d1 = if left { 0.5 * (self.cfg.dx[0] + self.cfg.dx[1]) } else { 0.5 * (self.cfg.dx[i] + self.cfg.dx[i1]) };
            let d2 = if left { 0.5 * (self.cfg.dx[1] + self.cfg.dx[2]) } else { 0.5 * (self.cfg.dx[i1] + self.cfg.dx[i2]) };
            let ext = |v: usize| -> f64 {
                let (w0, w1, w2) = (self.w[v][i], self.w[v][i1], self.w[v][i2]);
                let (s1, s2) = if left { ((w1 - w0) / d1, (w2 - w1) / d2) } else { ((w0 - w1) / d1, (w1 - w2) / d2) };
                w0 + h * limit(self.cfg.limiter, s1, s2)
            };
            let f = Prim { rho: ext(0), u: ext(1), p: ext(2), y: c.y };
            if f.rho > 0.0 && f.p > 0.0 {
                c = f;
            }
        }
        if left {
            c.u = -c.u;
        }
        let r = end::solve(&self.cfg.gas, &c, &ec, self.pb[slot]).map_err(|fail| Error::End { left, fail, time: self.t })?;
        self.pb[slot] = r.p_b;
        let yb = if r.u_b > 0.0 { c.y } else { ec.y0 };
        self.bnd[slot] = Prim { rho: r.rho_b, u: if left { -r.u_b } else { r.u_b }, p: r.p_b, y: yb };
        self.stats.solves += 1;
        self.stats.iters += r.iters as u64;
        let b = match r.iters { 0 => 0, 1..=2 => 1, 3..=5 => 2, 6..=10 => 3, 11..=20 => 4, _ => 5 };
        self.stats.hist[b] += 1;
        if r.iters > self.stats.max_iters {
            self.stats.max_iters = r.iters;
            self.stats.worst = (ec.psi, r.p_star / ec.p0, r.at_edge);
        }
        let mut f = r.flux;
        if left {
            // 端へ向かう向き（左）から，管の正の向きへ直す
            f.m = -f.m;
            f.e = -f.e;
            for y in f.y.iter_mut() {
                *y = -*y;
            }
        }
        Ok(f)
    }

    /// 右辺 $dq/dt$ を `k` に書く（E-P01〜E-P04 と源の項）．
    fn rhs(&mut self) -> Result<(), Error> {
        let n = self.n;
        self.primitives();
        self.f[0] = self.end_flux(true)?;
        self.f[n] = self.end_flux(false)?;
        self.slopes();
        let g = self.cfg.gas;
        for j in 1..n {
            let l = self.face(j - 1, 1.0);
            let r = self.face(j, -1.0);
            self.f[j] = hllc(&g, &l, &r); // E-P11
        }
        self.qwall = 0.0;
        for i in 0..n {
            let (al, ar) = (self.cfg.area[i], self.cfg.area[i + 1]);
            let (fl, fr) = (self.f[i], self.f[i + 1]);
            let v = self.vol[i];
            let d = self.cfg.diam[i];
            let (rho, u, p) = (self.w[0][i], self.w[1][i], self.w[2][i]);
            // E-P01：質量
            self.k[0][i] = -(ar * fr.m - al * fl.m) / v;
            // E-P02：運動量（断面積の項は静止を保つ形）．E-F03：摩擦
            let tau = match &self.cfg.friction {
                Some(fr) => wall::shear(&g, fr, rho, u, d),
                None => 0.0,
            };
            self.k[1][i] = (-(ar * fr.mom - al * fl.mom) + p * (ar - al)) / v - 4.0 / d * tau;
            // E-P03：全エネルギー．E-F04，E-F05：壁の熱
            let qw = match &self.cfg.heat {
                Some(ht) => {
                    let h = wall::heat_coeff(&g, self.cfg.friction.as_ref(), ht, rho, u, d);
                    let t = g.temperature(g.energy(rho, p));
                    wall::heat_flux(h, ht.tw, t)
                }
                None => 0.0,
            };
            self.k[2][i] = -(ar * fr.e - al * fl.e) / v + 4.0 / d * qw;
            self.qwall += 4.0 / d * qw * v;
            // E-P04：成分（段階 1a では反応なし）
            for k in 0..NY {
                self.k[3 + k][i] = -(ar * fr.y[k] - al * fl.y[k]) / v;
            }
        }
        Ok(())
    }

    fn valid(&self) -> Result<(), usize> {
        let g = self.cfg.gas;
        for i in 0..self.n {
            let rho = self.q[0][i];
            let u = self.q[1][i] / rho;
            let p = g.pressure(rho, self.q[2][i] / rho - 0.5 * u * u);
            let ok = rho > 0.0 && p > 0.0 && rho.is_finite() && p.is_finite() && (0..NY).all(|k| self.q[3 + k][i].is_finite());
            if !ok {
                return Err(i);
            }
        }
        Ok(())
    }

    fn fail(&mut self, e: Error) -> Error {
        for v in 0..NV {
            self.q[v].copy_from_slice(&self.q0[v]);
        }
        self.inflow = self.inflow0;
        self.stopped = Some(e);
        e
    }

    /// 1 ステップ進める（3 段 3 次の SSP Runge–Kutta）．`dt_max` より長くは進めない．進んだ時間を返す．
    pub fn step_once(&mut self, dt_max: f64) -> Result<f64, Error> {
        stub!();
        if let Some(e) = self.stopped {
            return Err(e);
        }
        for v in 0..NV {
            self.q0[v].copy_from_slice(&self.q[v]);
        }
        self.primitives();
        let dt = self.dt().min(dt_max);
        self.inflow0 = self.inflow;
        let coef = [(0.0, 1.0, 1.0 / 6.0), (0.75, 0.25, 1.0 / 6.0), (1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0)];
        for &(a, b, wgt) in &coef {
            if let Err(e) = self.rhs() {
                return Err(self.fail(e));
            }
            let (a0, an, n) = (self.cfg.area[0], self.cfg.area[self.n], self.n);
            let (f0, fnn) = (self.f[0], self.f[n]);
            self.inflow[0] += wgt * dt * (a0 * f0.m - an * fnn.m);
            self.inflow[2] += wgt * dt * (a0 * f0.e - an * fnn.e + self.qwall);
            for k in 0..NY {
                self.inflow[3 + k] += wgt * dt * (a0 * f0.y[k] - an * fnn.y[k]);
            }
            for v in 0..NV {
                let (q, q0, k) = (&mut self.q[v], &self.q0[v], &self.k[v]);
                for i in 0..q.len() {
                    q[i] = a * q0[i] + b * (q[i] + dt * k[i]);
                }
            }
            if let Err(cell) = self.valid() {
                let e = Error::NonPhysical { cell, time: self.t };
                return Err(self.fail(e));
            }
        }
        self.t += dt;
        self.steps += 1;
        self.last_dt = dt;
        Ok(dt)
    }

    /// 時間 `t_span` だけ進める（整数回のステップ．最後の刻みは `t_span` に合わせる）．進んだ時間を返す．
    pub fn step(&mut self, t_span: f64) -> Result<f64, Error> {
        let t_end = self.t + t_span;
        let start = self.t;
        while self.t < t_end {
            let rem = t_end - self.t;
            let dt = self.step_once(rem)?;
            if dt >= rem {
                self.t = t_end;
            }
        }
        Ok(self.t - start)
    }
}

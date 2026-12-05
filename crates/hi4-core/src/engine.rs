//! シリンダの幾何と弁（段階 3a．仕様 S-08）．`docs/model/eq-geometry.md` の E-K01〜E-K06，`eq-valve.md` の E-L01，E-L02．
//! 角度はすべて rad．1 サイクルは $4\pi$（720°）．

use std::f64::consts::PI;

/// 1 サイクルのクランク角 [rad]．
pub const CYCLE: f64 = 4.0 * PI;

/// シリンダの幾何（スライダ・クランク）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Geometry {
    /// 内径 $B$ [m]，行程 $S$ [m]，連接棒の長さ $l$ [m]，圧縮比 $\varepsilon$
    pub bore: f64,
    pub stroke: f64,
    pub rod: f64,
    pub cr: f64,
}

impl Geometry {
    /// E-K01：行程容積．
    pub fn vd(&self) -> f64 {
        stub!();
        0.25 * PI * self.bore * self.bore * self.stroke // E-K01
    }
    /// E-K02：すきま容積．
    pub fn vc(&self) -> f64 {
        self.vd() / (self.cr - 1.0) // E-K02
    }
    /// E-K04，E-K05：気筒のクランク角 $\theta_n$（圧縮上死点が 0）での体積．
    pub fn volume(&self, th: f64) -> f64 {
        stub!();
        let r = 0.5 * self.stroke;
        let s = th.sin();
        let xp = r * (1.0 - th.cos()) + self.rod - (self.rod * self.rod - r * r * s * s).sqrt(); // E-K04
        self.vc() + 0.25 * PI * self.bore * self.bore * xp // E-K05
    }
    /// E-K06：$dV/d\theta$．
    pub fn dvdth(&self, th: f64) -> f64 {
        stub!();
        let r = 0.5 * self.stroke;
        let (s, c) = th.sin_cos();
        0.25 * PI * self.bore * self.bore * r * s * (1.0 + r * c / (self.rod * self.rod - r * r * s * s).sqrt()) // E-K06
    }
    /// E-K04 のピストンの変位の 1 階と 2 階の微分 $x_p' = dx_p/d\theta$，$x_p'' = d^2x_p/d\theta^2$（S-14 の手順 2．慣性のトルク E-D05）．
    pub fn piston_derivs(&self, th: f64) -> (f64, f64) {
        let r = 0.5 * self.stroke;
        let (s, c) = th.sin_cos();
        let q = (self.rod * self.rod - r * r * s * s).sqrt();
        let d1 = r * s + r * r * s * c / q;
        let d2 = r * c + r * r * (c * c - s * s) / q + r.powi(4) * s * s * c * c / (q * q * q);
        (d1, d2)
    }
}

/// カムの位相（設定の一定の値か，回転数と負荷の表）．
#[derive(Clone, Debug, PartialEq)]
pub enum CamPhase {
    Fixed(f64),
    /// 格子（回転数 [rpm]，負荷）と値 [rad]（`phi[i * load.len() + j]` が `rpm[i]`，`load[j]` の値）．格子の上の双 1 次の補間．格子の外は端の値
    Table { rpm: Vec<f64>, load: Vec<f64>, phi: Vec<f64> },
}

fn locate(xs: &[f64], x: f64) -> (usize, f64) {
    if xs.len() == 1 || x <= xs[0] {
        return (0, 0.0);
    }
    if x >= xs[xs.len() - 1] {
        return (xs.len() - 2, 1.0);
    }
    let i = xs.windows(2).position(|w| x < w[1]).unwrap_or(xs.len() - 2);
    (i, (x - xs[i]) / (xs[i + 1] - xs[i]))
}

impl CamPhase {
    /// 回転数 [rpm] と負荷での位相 [rad]．
    pub fn value(&self, rpm: f64, load: f64) -> f64 {
        match self {
            CamPhase::Fixed(v) => *v,
            CamPhase::Table { rpm: rs, load: ls, phi } => {
                let nl = ls.len();
                let (i, a) = locate(rs, rpm);
                let (j, b) = locate(ls, load);
                let at = |i: usize, j: usize| phi[i.min(rs.len() - 1) * nl + j.min(nl - 1)];
                let (i1, j1) = (if rs.len() > 1 { i + 1 } else { i }, if nl > 1 { j + 1 } else { j });
                (1.0 - a) * ((1.0 - b) * at(i, j) + b * at(i, j1)) + a * ((1.0 - b) * at(i1, j) + b * at(i1, j1))
            }
        }
    }
}

/// 弁（同じ動きの弁をまとめる）．
#[derive(Clone, Debug, PartialEq)]
pub struct Valve {
    /// 開き始めの角度 $\theta_o$（位相 0 のとき）[rad]，作用角 $\Delta\theta_v$ [rad]，最大の揚程 [m]，弁の径 [m]，弁の数，流量係数
    pub theta_o: f64,
    pub duration: f64,
    pub lmax: f64,
    pub d_v: f64,
    pub n_v: u32,
    pub cd: f64,
    pub phase: CamPhase,
}

impl Valve {
    /// E-L01：揚程（$\lambda = 64\xi^3(1 - \xi)^3$．$\xi$ は開き始めからの角度を作用角で割った値．1 サイクルで巡回）．
    pub fn lift(&self, th: f64, phi: f64) -> f64 {
        stub!();
        let xi = (th - self.theta_o - phi).rem_euclid(CYCLE) / self.duration;
        if xi >= 1.0 {
            return 0.0;
        }
        let q = xi * (1.0 - xi);
        self.lmax * 64.0 * q * q * q // E-L01
    }
    /// E-L02：幾何学的な開口面積．
    pub fn area(&self, lift: f64) -> f64 {
        stub!();
        self.n_v as f64 * (PI * self.d_v * lift).min(0.25 * PI * self.d_v * self.d_v) // E-L02
    }
}

/// 弁の流量係数の式の設定（E-L03．S-08 の手順 10）：傾き $\alpha$ と上下限．$C_{d,0}$ は弁の設定の `cd`．既定は $\alpha = 0$，下限 0，上限 1（揚程によらない）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CdLaw {
    pub alpha: f64,
    pub cd_min: f64,
    pub cd_max: f64,
}

impl Default for CdLaw {
    fn default() -> Self {
        CdLaw { alpha: 0.0, cd_min: 0.0, cd_max: 1.0 }
    }
}

impl CdLaw {
    /// E-L03：流量係数．揚程と径の比は 1/4（開口面積がポートの面積で頭打ちになる所）で止める．
    pub fn cd(&self, cd0: f64, lift: f64, d_v: f64) -> f64 {
        stub!();
        (cd0 - self.alpha * (lift / d_v).min(0.25)).clamp(self.cd_min, self.cd_max) // E-L03
    }
    /// 設定が正しいか：傾きが 0 以上，上下限が 0 ≤ 下限 ≤ 上限 ≤ 1，有効な開口面積が揚程について減らない（$C_{d,0} \ge \alpha/2$）．
    pub fn valid(&self, cd0: f64) -> bool {
        self.alpha >= 0.0 && self.alpha.is_finite() && self.cd_min >= 0.0 && self.cd_min <= self.cd_max && self.cd_max <= 1.0 && cd0 >= 0.5 * self.alpha
    }
}

/// E-K03：点火の順序 `order`（気筒の番号 1〜4．既定 1–3–4–2）から，気筒 1〜4 の位相 $\Delta_n$ [rad]（S-13 の手順 1）．
/// $k$ 番目に点火する気筒の位相は $(k-1)\cdot 180^\circ$．$\theta_n = \theta - \Delta_n$ なので，位相の大きい気筒ほど遅れて上死点に来る．
/// 順序が 1〜4 の並べ替えでなければ `None`．
pub fn firing_offsets(order: [usize; 4]) -> Option<[f64; 4]> {
    let mut off = [f64::NAN; 4];
    for (k, &c) in order.iter().enumerate() {
        if !(1..=4).contains(&c) || !off[c - 1].is_nan() {
            return None;
        }
        off[c - 1] = k as f64 * std::f64::consts::PI; // E-K03
    }
    Some(off)
}

//! A/F センサ（限界電流式．段階 4f．仕様 S-18）．`docs/model/eq-sensor.md` の E-AF01〜E-AF03．

use crate::thermo::{RealGas, ThermoFail, Warm, CO, H2, O2};
use crate::NY;

/// 空気 1 mol の中の O₂ を 1 としたときのモル数（O₂ : N₂ = 1 : 3.76．熱の性質の空気と同じ．S-19 の決めごと 2）．
pub const AIR_MOL: f64 = 4.76;
/// 希薄の側の換算の範囲の下限（空気の φ_s = 0 が丸めで負になった値を「無い」にしない．S-18 の手順 5 の 3）．
pub const PHI_LEAN_MIN: f64 = -1e-9;

/// センサの設定（S-18 の手順 6．既定は量の表の値と，推定の $p_{ref}$，$\tau_s$）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AfSensor {
    /// 感度 $G_{AF}$ [A]（圧力 $p_{ref}$ で，O₂ のモル分率 1 あたり．既定 12.15 mA）
    pub g_af: f64,
    /// 拡散係数の O₂ に対する比（既定 H₂ 4.0，CO 1.07）
    pub d_h2: f64,
    pub d_co: f64,
    /// 圧力による変化の定数 $k_p$ [Pa]（既定 50 kPa）と，基準の圧力 $p_{ref}$ [Pa]（既定 101.325 kPa）
    pub k_p: f64,
    pub p_ref: f64,
    /// 換算の基準の組成の水性ガス反応の定数 $K_{ref}$（既定 3.5）と，燃料の H/C の比 $y$
    pub k_ref: f64,
    pub y_hc: f64,
    /// 応答の時定数 $\tau_s$ [s]（既定 50 ms．1 ms 以上）
    pub tau_s: f64,
}

impl AfSensor {
    /// 既定の値．燃料の H/C の比は熱の性質と同じ値にする．
    pub fn new(rg: &RealGas) -> Self {
        AfSensor { g_af: 12.15e-3, d_h2: 4.0, d_co: 1.07, k_p: 50.0e3, p_ref: 101_325.0, k_ref: 3.5, y_hc: rg.y_hc, tau_s: 0.05 }
    }

    /// E-AF01：定常のポンプ電流 [A]．`x` は O₂，CO，H₂ のモル分率，`p` は圧力 [Pa]．
    pub fn pump_current_ss(&self, x: [f64; 3], p: f64) -> f64 {
        let f_p = p * (self.k_p + self.p_ref) / (self.p_ref * (self.k_p + p));
        self.g_af * f_p * (x[0] - 0.5 * self.d_co * x[1] - 0.5 * self.d_h2 * x[2]) // E-AF01
    }

    /// E-AF03 の基準の組成（O₂，CO，H₂ のモル分率）．$\phi \le 1$ は完全燃焼，$\phi \gt 1$ は O₂ が 0 で，CO と H₂ は C，H，O の収支と $K_{ref}$ から．
    /// 当量比が正でないか，リッチで収支が成り立たなければ `None`．
    pub fn reference(&self, phi: f64) -> Option<[f64; 3]> {
        if !(phi > 0.0 && phi.is_finite()) {
            return None;
        }
        let y = self.y_hc;
        let a = 1.0 + 0.25 * y;
        if phi <= 1.0 {
            return Some([a * (1.0 - phi) / (phi * 0.25 * y + AIR_MOL * a), 0.0, 0.0]); // E-AF03
        }
        // 燃料の C 1 mol あたり：CO₂ = 1 − c，CO = c，H₂O = w，H₂ = h − w．O の収支 w = o + c（o = 2a/φ − 2），水性ガス反応 w c = K (1 − c)(h − w)
        let (h, o, k) = (0.5 * y, 2.0 * a / phi - 2.0, self.k_ref);
        let (qa, qb, qc) = (k - 1.0, k * (h - o + 1.0) + o, k * (h - o));
        let disc = qb * qb - 4.0 * qa * qc;
        if disc.is_nan() || disc < 0.0 {
            return None;
        }
        let c = 2.0 * qc / (qb + disc.sqrt()); // 小さい方の根（桁落ちしない形）
        let w = o + c;
        if !((0.0..=1.0).contains(&c) && w >= 0.0 && w <= h) {
            return None;
        }
        let n_tot = 1.0 + h + (AIR_MOL - 1.0) * a / phi;
        Some([0.0, c / n_tot, (h - w) / n_tot])
    }

    /// E-AF03：出力から換算した当量比．範囲の外（$\phi_s \lt 0$ か，$\phi = 2$ の値よりリッチ）と，有限でない電流は `None`（値を丸めない）．
    pub fn phi_from_current(&self, ip: f64) -> Option<f64> {
        if !ip.is_finite() {
            return None;
        }
        let (y, g) = (self.y_hc, self.g_af);
        let a = 1.0 + 0.25 * y;
        if ip >= 0.0 {
            let x = ip / g;
            let phi = a * (1.0 - AIR_MOL * x) / (a + x * 0.25 * y); // E-AF03（希薄と量論．基準の組成の式を φ について解いた形）
            return (phi >= PHI_LEAN_MIN).then_some(phi);
        }
        // リッチ：G Σ ν D x_ref(φ) = I_p を 1 ≤ φ ≤ 2 で挟み込む（左辺は φ について単調に減る）
        let f = |phi: f64| self.reference(phi).map(|x| g * (x[0] - 0.5 * self.d_co * x[1] - 0.5 * self.d_h2 * x[2]) - ip);
        let (mut lo, mut hi) = (1.0_f64, 2.0_f64);
        if f(hi)? > 0.0 {
            return None;
        }
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if mid <= lo || mid >= hi {
                break;
            }
            if f(mid)? > 0.0 { lo = mid } else { hi = mid }
        }
        Some(0.5 * (lo + hi))
    }
}

/// センサの位置の気体の O₂，CO，H₂ のモル分率（S-18 の手順 2）：10 種のモル数（拘束した平衡の組成）と燃料の蒸気のモル数の和で割る．
pub fn mole_fractions(rg: &RealGas, t: f64, rho: f64, y: &[f64; NY], warm: &mut Warm) -> Result<[f64; 3], ThermoFail> {
    let n = rg.props(t, rho, y, warm)?.n;
    let tot: f64 = n.iter().sum::<f64>() + y[1].max(0.0) / rg.m_f;
    Ok([n[O2] / tot, n[CO] / tot, n[H2] / tot])
}

/// センサを置く所（S-18 の手順 1）：管の番号とセルの番号．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SensorProbe {
    pub pipe: usize,
    pub cell: usize,
    pub cfg: AfSensor,
}

/// センサの瞬時の値（S-18 の手順 7）：ポンプ電流 $I_p$，定常の値 $I_{p,ss}$ [A]，換算した当量比（範囲の外なら None），その位置の O₂，CO，H₂ のモル分率と圧力．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SensorState {
    pub ip: f64,
    pub ip_ss: f64,
    pub phi_s: Option<f64>,
    pub x: [f64; 3],
    pub p: f64,
}

/// 1 サイクルの記録（S-18 の手順 7）：瞬時に換算した当量比の時間の平均 $\bar\phi_s$（「無い」時間があったサイクルは None），電流の時間の平均 [A]．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SensorRecord {
    pub phi_mean: Option<f64>,
    pub ip_mean: f64,
}

//! 壁面の摩擦と熱伝達（`docs/model/eq-wall.md` の E-F01〜E-F05，E-U00）．

use crate::gas::Gas;

/// 摩擦の設定．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Friction {
    /// 摩擦係数の倍率 $k_f$
    pub kf: f64,
    /// 層流の $(f\,Re)_{lam}$（円管 16，正方形のセル 14.2）
    pub f_re: f64,
}

/// 壁の熱の設定（E-U00：壁温は一定）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Heat {
    /// 熱伝達の倍率 $k_h$
    pub kh: f64,
    /// 壁温 $T_w$ [K]
    pub tw: f64,
}

const RE_LAM: f64 = 2300.0;

/// E-F01：Reynolds 数．
#[inline]
pub fn reynolds(gas: &Gas, rho: f64, u: f64, d: f64) -> f64 {
    rho * u.abs() * d / gas.mu
}

/// E-F02：摩擦係数（乱流の枝．層流は E-F03，E-F04 で積の形にするので使わない）．
#[inline]
fn f_turb(fr: &Friction, re: f64) -> f64 {
    fr.kf * 0.0791 * re.powf(-0.25)
}

/// E-F03：壁面のせん断応力（層流は $f$ を通さない形．$u = 0$ で厳密に $0$）．
#[inline]
pub fn shear(gas: &Gas, fr: &Friction, rho: f64, u: f64, d: f64) -> f64 {
    stub!();
    let re = reynolds(gas, rho, u, d);
    if re < RE_LAM {
        fr.kf * fr.f_re * gas.mu * u / (2.0 * d)
    } else {
        f_turb(fr, re) * 0.5 * rho * u * u.abs()
    }
}

/// E-F04：熱伝達率（層流は Nusselt 数 3.66．乱流は Reynolds–Colburn で，下限は層流の値）．
#[inline]
pub fn heat_coeff(gas: &Gas, fr: Option<&Friction>, ht: &Heat, rho: f64, u: f64, d: f64) -> f64 {
    stub!();
    let cp = gas.cp();
    let lam = 3.66 * cp * gas.mu / (gas.pr * d);
    let re = reynolds(gas, rho, u, d);
    let h = match fr {
        Some(fr) if re >= RE_LAM => {
            let g = f_turb(fr, re) * rho * u.abs();
            (0.5 * g * cp * gas.pr.powf(-2.0 / 3.0)).max(lam)
        }
        _ => lam,
    };
    ht.kh * h
}

/// E-F05：壁から気体への熱流束 $q_w = h_c (T_w - T)$．
#[inline]
pub fn heat_flux(h: f64, tw: f64, t: f64) -> f64 {
    stub!();
    h * (tw - t)
}

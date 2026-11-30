//! 壁面の摩擦と熱伝達と壁温（`docs/model/eq-wall.md` の E-F01〜E-F05，E-U00，E-U01）．

use crate::gas::Gas;

/// 摩擦の設定．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Friction {
    /// 摩擦係数の倍率 $k_f$
    pub kf: f64,
    /// 層流の $(f\,Re)_{lam}$（円管 16，正方形のセル 14.2）
    pub f_re: f64,
}

/// 壁の熱容量の設定（E-U01．S-07）．円管の肉厚として，セルごとの熱容量と内外の面積を決める．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WallMass {
    /// 壁の厚さ $t_w$ [m]
    pub thickness: f64,
    /// 壁の密度 [kg/m³] と比熱 [J/(kg·K)]
    pub rho: f64,
    pub c: f64,
    /// 外側の熱伝達率 $h_e$ [W/(m²·K)] と周りの温度 $T_{amb}$ [K]
    pub h_e: f64,
    pub t_amb: f64,
}

/// E-U01：壁温の変化の速さ $dT_w/dt$．`q_gas` は壁から気体へ入る熱 [W]（E-P03 の熱の項と同じ数），`c_w` は壁の熱容量 [J/K]．
#[inline]
pub fn wall_rate(c_w: f64, q_gas: f64, h_e: f64, a_e: f64, t_amb: f64, tw: f64) -> f64 {
    stub!();
    (-q_gas - h_e * a_e * (tw - t_amb)) / c_w // E-U01
}

/// 壁の熱の設定（E-U00：壁温は一定．`PipeConfig::wall_mass` があれば `tw` は初めの壁温）．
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

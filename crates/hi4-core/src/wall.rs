//! 壁面の摩擦と熱伝達と壁温（`docs/model/eq-wall.md` の E-F01〜E-F05，E-U00，E-U01，E-U02）．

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

/// 触媒の担体の熱容量の設定（E-U02．S-27 の手順 1，2，7）．担体の管（`PipeConfig::monolith`）にだけ付ける．
/// `rho_s` と `k_s` は担体の材料の値（空隙を含まない）．開口率 $(1 - \varepsilon_{OFA})$ は管がセルごとの量を作るときに 1 回だけ掛ける（利用者の指摘）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MonoMass {
    /// 前面の断面積 $A_{front}$ [m²] と開口率 $\varepsilon_{OFA}$（管の断面積は $\varepsilon_{OFA} A_{front}$）
    pub a_front: f64,
    pub ofa: f64,
    /// 材料の密度 [kg/m³]，比熱 [J/(kg·K)]，熱伝導率 [W/(m·K)]
    pub rho_s: f64,
    pub c_s: f64,
    pub k_s: f64,
    /// 外側の熱伝達率 $h_e$ [W/(m²·K)] と周りの温度 $T_{amb}$ [K]
    pub h_e: f64,
    pub t_amb: f64,
}

impl MonoMass {
    /// 既定（推定．400 cpsi，壁 4 mil の cordierite，前面の径 105 mm．S-27 の手順 7）：かさ密度 $\rho_s(1 - \varepsilon_{OFA})$ = 420 kg/m³．
    pub fn new(a_front: f64) -> Self {
        let ofa = 0.76;
        MonoMass { a_front, ofa, rho_s: 420.0 / (1.0 - ofa), c_s: 1000.0, k_s: 1.0, h_e: 5.0, t_amb: 300.0 }
    }
    /// 設定が正しいか．
    pub fn valid(&self) -> bool {
        let pos = |x: f64| x > 0.0 && x.is_finite();
        let nonneg = |x: f64| x >= 0.0 && x.is_finite();
        pos(self.a_front) && self.ofa > 0.0 && self.ofa < 1.0 && pos(self.rho_s) && pos(self.c_s) && nonneg(self.k_s) && nonneg(self.h_e) && pos(self.t_amb)
    }
}

/// E-U02：担体の温度の変化の速さ $dT_{w,i}/dt$．`q_gas` は担体から気体へ入る熱 [W]（E-P03 の熱の項と同じ数），`cond` は隣のセルから軸方向に入る熱の和
/// $G_{s,i+1/2}(T_{i+1} - T_i) - G_{s,i-1/2}(T_i - T_{i-1})$ [W]，`c` は担体の熱容量 [J/K]．
#[inline]
pub fn mono_rate(c: f64, q_gas: f64, cond: f64, h_e: f64, a_e: f64, t_amb: f64, tw: f64) -> f64 {
    stub!();
    (-q_gas + cond - h_e * a_e * (tw - t_amb)) / c // E-U02
}

/// 壁の熱の設定（E-U00：壁温は一定．`PipeConfig::wall_mass` があれば `tw` は初めの壁温）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Heat {
    /// 熱伝達の倍率 $k_h$
    pub kh: f64,
    /// 壁温 $T_w$ [K]
    pub tw: f64,
}

/// 層流と乱流を混ぜる区間の Reynolds 数（E-F02．外部のレビュー 3 の P1-4-1）．
const RE_LO: f64 = 2100.0;
const RE_HI: f64 = 4000.0;

/// E-F02：層流と乱流を混ぜる重み $w = 3\tau^2 - 2\tau^3$，$\tau = (Re - 2100)/1900$（$[0, 1]$ に切る）．
#[inline]
pub fn transition_weight(re: f64) -> f64 {
    let t = ((re - RE_LO) / (RE_HI - RE_LO)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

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

/// E-F03：壁面のせん断応力（層流の項は $f$ を通さない形．$u = 0$ で厳密に $0$．層流と乱流は E-F02 の重みで混ぜる）．
#[inline]
pub fn shear(gas: &Gas, fr: &Friction, rho: f64, u: f64, d: f64) -> f64 {
    stub!();
    let re = reynolds(gas, rho, u, d);
    let lam = fr.kf * fr.f_re * gas.mu * u / (2.0 * d);
    let w = transition_weight(re); // E-F02
    if w == 0.0 {
        return lam;
    }
    let turb = f_turb(fr, re) * 0.5 * rho * u * u.abs();
    if w == 1.0 { turb } else { (1.0 - w) * lam + w * turb }
}

/// E-F04：熱伝達率（層流は Nusselt 数 3.66．乱流は Reynolds–Colburn で，下限は層流の値）．
#[inline]
pub fn heat_coeff(gas: &Gas, fr: Option<&Friction>, ht: &Heat, rho: f64, u: f64, d: f64) -> f64 {
    stub!();
    let cp = gas.cp();
    let lam = 3.66 * cp * gas.mu / (gas.pr * d);
    let re = reynolds(gas, rho, u, d);
    let w = transition_weight(re); // E-F02
    let h = match fr {
        Some(fr) if w > 0.0 => {
            let g = f_turb(fr, re) * rho * u.abs();
            let turb = (0.5 * g * cp * gas.pr.powf(-2.0 / 3.0)).max(lam);
            if w == 1.0 { turb } else { (1.0 - w) * lam + w * turb }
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

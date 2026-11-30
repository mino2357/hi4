//! 管のセルの CO と NO の反応速度（段階 1c．仕様 S-04）．`docs/model/eq-chem.md` の E-R01，E-R03〜E-R05．
//!
//! 反応で変わるのは内訳の CO と NO の質量分率だけで，基底の 4 成分と元素の量は変わらない．
//! 係数（温度，平衡の濃度，速度定数）は反応の初めの値に固定して，CO は指数の形で厳密に，NO は後退 Euler で進める．

use crate::thermo::{molar_mass, RealGas, ThermoFail, Warm, CO, H, N2, NO, NS, O, O2, OH};
use crate::NY;

/// 速度定数 [m³/(mol·s)]（S-04 の手順 2．Heywood 1988 の表と，$k_c^-$ は分子あたりの値に Avogadro 数を掛けた値）．
/// $k_a^{+}$：$\mathrm{CO} + \mathrm{OH} \to \mathrm{CO_2} + \mathrm{H}$．
#[inline]
pub fn k_a_fwd(t: f64) -> f64 {
    6.76e4 * (t / 1102.0).exp()
}
/// $k_c^{-}$：$\mathrm{CO} + \mathrm{O_2} \to \mathrm{CO_2} + \mathrm{O}$．
#[inline]
pub fn k_c_rev(t: f64) -> f64 {
    2.5e6 * (-24_000.0 / t).exp()
}
/// $k_1^{+}$：$\mathrm{O} + \mathrm{N_2} \to \mathrm{NO} + \mathrm{N}$．
#[inline]
pub fn k_1_fwd(t: f64) -> f64 {
    7.6e7 * (-38_000.0 / t).exp()
}
/// $k_2^{-}$：$\mathrm{NO} + \mathrm{O} \to \mathrm{N} + \mathrm{O_2}$．
#[inline]
pub fn k_2_rev(t: f64) -> f64 {
    1.5e3 * t * (-19_500.0 / t).exp()
}
/// $k_3^{-}$：$\mathrm{NO} + \mathrm{H} \to \mathrm{N} + \mathrm{OH}$．
#[inline]
pub fn k_3_rev(t: f64) -> f64 {
    2.0e8 * (-23_650.0 / t).exp()
}

/// 反応の初めに固定する係数（濃度は mol/m³）．
#[derive(Clone, Copy, Debug)]
pub struct Rates {
    /// 平衡の CO の濃度 $[\mathrm{CO}]_e$
    pub co_e: f64,
    /// $\lambda_{\mathrm{CO}} = k_a^{+}[\mathrm{OH}]_e + k_c^{-}[\mathrm{O_2}]_e$ [1/s]
    pub lam_co: f64,
    /// 平衡の NO の濃度 $[\mathrm{NO}]_e$
    pub no_e: f64,
    /// $R_1 = k_1^{+}[\mathrm{O}]_e[\mathrm{N_2}]_e$ [mol/(m³·s)]
    pub r1: f64,
    /// $S = k_2^{-}[\mathrm{O}]_e + k_3^{-}[\mathrm{H}]_e$ [1/s]
    pub s: f64,
}

impl RealGas {
    /// E-R01：拘束しない平衡（CO と NO も動かす 10 種）．単位質量あたりのモル数 [mol/kg]．
    pub fn equilibrium(&self, t: f64, rho: f64, y: &[f64; NY], warm: &mut Warm) -> Result<[f64; NS], ThermoFail> {
        stub!();
        let (b, _, _, _) = self.elements(y);
        let before = self.newton_count();
        let n = self.gibbs(t, rho, &b, &[-1.0; NS], warm); // E-R01
        self.count_eq(before);
        n
    }

    /// 温度と密度と組成から，反応の係数を求める（E-R03，E-R04 の係数）．
    pub fn rates(&self, t: f64, rho: f64, y: &[f64; NY], warm: &mut Warm) -> Result<Rates, ThermoFail> {
        stub!();
        let n = self.equilibrium(t, rho, y, warm)?;
        let c = |j: usize| rho * n[j];
        Ok(Rates {
            co_e: c(CO),
            lam_co: k_a_fwd(t) * c(OH) + k_c_rev(t) * c(O2), // E-R03
            no_e: c(NO),
            r1: k_1_fwd(t) * c(O) * c(N2), // E-R04
            s: k_2_rev(t) * c(O) + k_3_rev(t) * c(H),
        })
    }
}

/// E-R03：CO の濃度を $\Delta t$ だけ進める（係数が一定なら厳密．値は初めと平衡の間）．
#[inline]
pub fn co_step(co: f64, r: &Rates, dt: f64) -> f64 {
    r.co_e + (co - r.co_e) * (-r.lam_co * dt).exp()
}

/// E-R04：NO の生成の速さ $\dot w_{\mathrm{NO}}$ [mol/(m³·s)] と，NO の濃度での微分．分母が $0$ なら $0$．
#[inline]
pub fn w_no(no: f64, r: &Rates) -> (f64, f64) {
    let e2 = r.no_e * r.no_e;
    let d = r.s * e2 + r.r1 * no;
    if d == 0.0 {
        return (0.0, 0.0);
    }
    let num = 2.0 * r.r1 * r.s * (e2 - no * no);
    let w = num / d;
    let dw = (-4.0 * r.r1 * r.s * no - w * r.r1) / d;
    (w, dw)
}

/// E-R04：NO の濃度を後退 Euler で $\Delta t$ だけ進める．根は初めの値と平衡の値の間に 1 つだけあり，挟み込みの Newton 法で求める（相対 1e-12）．
pub fn no_step(no: f64, r: &Rates, dt: f64) -> Result<f64, ThermoFail> {
    let g = |x: f64| -> (f64, f64) {
        let (w, dw) = w_no(x, r);
        (x - no - dt * w, 1.0 - dt * dw)
    };
    let (mut lo, mut hi) = if no <= r.no_e { (no, r.no_e) } else { (r.no_e, no) };
    let scale = no.abs().max(r.no_e.abs());
    if hi - lo <= 1e-12 * scale {
        return Ok(no);
    }
    let (glo, _) = g(lo);
    if glo == 0.0 {
        return Ok(lo);
    }
    let (ghi, _) = g(hi);
    if ghi == 0.0 {
        return Ok(hi);
    }
    // g は lo で負，hi で正（w は NO が平衡より少なければ正）
    if !(glo < 0.0 && ghi > 0.0) {
        return Err(ThermoFail::Equilibrium);
    }
    let mut x = 0.5 * (lo + hi);
    for _ in 0..200 {
        let (gv, dg) = g(x);
        if gv == 0.0 {
            return Ok(x);
        }
        if gv < 0.0 { lo = x } else { hi = x }
        if hi - lo <= 1e-12 * scale {
            return Ok(0.5 * (lo + hi));
        }
        let xn = x - gv / dg;
        // 一歩が丸めの大きさなら，Newton の値で止める（区間の端に重なるので，挟み込みの判定より先に見る）
        if dg > 0.0 && (xn - x).abs() <= 1e-12 * scale {
            return Ok(xn.clamp(lo, hi));
        }
        x = if dg > 0.0 && xn > lo && xn < hi { xn } else { 0.5 * (lo + hi) };
    }
    Err(ThermoFail::Equilibrium)
}

/// E-R05：セルの CO と NO の質量分率を，密度と内部エネルギーを一定にして $\Delta t$ だけ進める（温度は反応の初めの値に固定）．
pub fn react(g: &RealGas, t: f64, rho: f64, y: &mut [f64; NY], dt: f64, warm: &mut Warm) -> Result<Rates, ThermoFail> {
    stub!();
    let r = g.rates(t, rho, y, warm)?;
    let (m_co, m_no) = (molar_mass(CO), molar_mass(NO));
    let co = rho * y[4] / m_co;
    let no = rho * y[5] / m_no;
    let co1 = co_step(co, &r, dt);
    let no1 = no_step(no, &r, dt)?;
    y[4] = co1 * m_co / rho; // E-R05
    y[5] = no1 * m_no / rho;
    Ok(r)
}

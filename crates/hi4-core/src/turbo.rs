//! コンプレッサ（段階 5a．仕様 S-20）と，容積の間の弁．`docs/model/eq-compressor.md` の E-C01〜E-C11 と `eq-orifice.md` の E-O01，E-O02．

use crate::thermo::{RealGas, ThermoFail, Warm, NS, RU};
use crate::NY;

/// コンプレッサの設定（S-20 の手順 10．既定は推定）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CompressorConfig {
    /// 翼車の径 $D_c$ [m]（既定 52 mm）
    pub d_c: f64,
    /// 揚程係数の曲線（E-C11）：流量 0 の値 $\Psi_0$（既定 1.04），半分の高さ $H$（0.03），半分の幅 $W$（0.03）
    pub psi_0: f64,
    pub h: f64,
    pub w: f64,
    /// slip factor $\sigma_c$（既定 0.85）
    pub sigma: f64,
    /// 気体の柱の等価な長さ $L_c$ [m]（既定 0.3）と断面積 $A_c$ [m²]（既定 $1.0\times10^{-3}$）
    pub l_c: f64,
    pub a_c: f64,
    /// map の基準の温度 [K] と圧力 [Pa]（既定 298.15 K，101.325 kPa）
    pub t_ref: f64,
    pub p_ref: f64,
}

impl Default for CompressorConfig {
    fn default() -> Self {
        CompressorConfig { d_c: 0.052, psi_0: 1.04, h: 0.03, w: 0.03, sigma: 0.85, l_c: 0.3, a_c: 1.0e-3, t_ref: 298.15, p_ref: 101_325.0 }
    }
}

impl CompressorConfig {
    /// 設定が正しいか（S-20 のテストの 8）．
    pub fn valid(&self) -> bool {
        let pos = |x: f64| x > 0.0 && x.is_finite();
        pos(self.d_c) && pos(self.l_c) && pos(self.a_c) && pos(self.sigma) && pos(self.w) && pos(self.t_ref) && pos(self.p_ref) && self.h >= 0.0 && self.h.is_finite() && self.psi_0 >= 0.0 && self.psi_0.is_finite()
    }
}

/// E-C09：翼の先端の周速．
pub fn tip_speed(d_c: f64, omega: f64) -> f64 {
    0.5 * d_c * omega // E-C09
}

/// E-C10：流量係数．$U_c = 0$ では $\dot m_c$ の符号の無限大（$\dot m_c = 0$ なら 0）．
pub fn flow_coeff(mdot: f64, rho01: f64, d_c: f64, u: f64) -> f64 {
    if u == 0.0 {
        return if mdot > 0.0 { f64::INFINITY } else if mdot < 0.0 { f64::NEG_INFINITY } else { 0.0 };
    }
    mdot / (rho01 * 0.25 * std::f64::consts::PI * d_c * d_c * u) // E-C10
}

/// E-C11：揚程係数の曲線（Moore と Greitzer の 3 次式を 0 と $\Psi_0 + 2H$ の間に収める）．流量係数が $\pm\infty$ でも有限．
pub fn head_coeff(phi: f64, c: &CompressorConfig) -> f64 {
    let top = c.psi_0 + 2.0 * c.h;
    if phi == f64::INFINITY {
        return 0.0;
    }
    if phi == f64::NEG_INFINITY {
        return top;
    }
    let x = phi / c.w - 1.0;
    (c.psi_0 + c.h * (1.0 + 1.5 * x - 0.5 * x * x * x)).clamp(0.0, top) // E-C11
}

/// E-C11 の傾き $d\Psi_c/d\Phi_c$（上下限の中で．K-02 と線形化に使う）．
pub fn head_slope(phi: f64, c: &CompressorConfig) -> f64 {
    let x = phi / c.w - 1.0;
    1.5 * c.h * (1.0 - x * x) / c.w
}

/// コンプレッサの瞬時の値（S-20 の範囲の 4）．
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CompressorState {
    /// 流量 $\dot m_c$ [kg/s]（状態量）
    pub mdot: f64,
    pub phi: f64,
    pub psi: f64,
    pub pi: f64,
    /// 効率 $\eta_c = \Psi_c/(2\sigma_c)$（E-C04．出力）
    pub eta: f64,
    /// 動力 $P_c$ [W]（E-C08）
    pub power: f64,
    /// 修正流量 [kg/s] と修正回転数 [rad/s]（E-C01，E-C02）
    pub mdot_corr: f64,
    pub n_corr: f64,
    /// 周速 $U_c$ [m/s]
    pub u: f64,
}

/// 圧力比（E-C03，E-C06）．比熱が一定の気体は閉じた形．6 成分の気体は入口の組成を凍結し，$h(T_{02s}) = h_{01} + \Psi_c U_c^2/2$ を
/// $T_{02s}$ について Illinois 法で解き，同じエントロピーの条件 $s^\circ(T_{02s}) - R\ln p_{02s} = s^\circ(T_{01}) - R\ln p_{01}$ から $\Pi_c$ を閉じた形で出す（S-20 の手順 4）．
pub fn pressure_ratio(head: f64, t01: f64, gas: &crate::Gas, real: Option<(&RealGas, &[f64; NS], f64)>) -> Result<f64, ThermoFail> {
    if head == 0.0 {
        return Ok(1.0);
    }
    match real {
        None => {
            let cp = gas.gamma * gas.r / (gas.gamma - 1.0);
            Ok((1.0 + head / (cp * t01)).powf(gas.gamma / (gas.gamma - 1.0))) // E-C03，E-C06
        }
        Some((rg, n, nf)) => {
            let r = RU * (n.iter().sum::<f64>() + nf);
            let (h01, s01) = rg.frozen_hs(n, nf, t01);
            let target = h01 + head; // E-C06
            let f = |t: f64| rg.frozen_hs(n, nf, t).0 - target;
            // 挟み込み：T01 から上へ，比熱の下限の見積もりで広げる
            let (mut lo, mut flo) = (t01, -head);
            let mut hi = t01 + head / (0.5 * r);
            let mut fhi = f(hi);
            let mut k = 0;
            while fhi < 0.0 {
                hi = t01 + 2.0 * (hi - t01);
                fhi = f(hi);
                k += 1;
                if k > 60 || !hi.is_finite() {
                    return Err(ThermoFail::OutOfRange);
                }
            }
            // Illinois 法（S-02 と同じ．回数の上限 200）
            let mut side = 0i8;
            let mut t = hi;
            for _ in 0..200 {
                t = (lo * fhi - hi * flo) / (fhi - flo);
                if !(t > lo && t < hi) {
                    t = 0.5 * (lo + hi);
                }
                let ft = f(t);
                if ft == 0.0 || (hi - lo) <= 4.0 * f64::EPSILON * hi {
                    break;
                }
                if (ft > 0.0) == (fhi > 0.0) {
                    hi = t;
                    fhi = ft;
                    if side == 1 {
                        flo *= 0.5;
                    }
                    side = 1;
                } else {
                    lo = t;
                    flo = ft;
                    if side == -1 {
                        fhi *= 0.5;
                    }
                    side = -1;
                }
            }
            let s02 = rg.frozen_hs(n, nf, t).1;
            let pi = ((s02 - s01) / r).exp(); // E-C03（凍結した組成の理想気体の混合物）
            if pi.is_finite() && pi > 0.0 {
                Ok(pi)
            } else {
                Err(ThermoFail::OutOfRange)
            }
        }
    }
}

/// 容積へのエネルギーの流れ（E-C07，E-C08．S-20 の手順 6 の 2）：入口の容積へ入る数と出口の容積へ入る数 [W]．
/// 風上の容積から $\lvert\dot m_c\rvert h_{up}$ が出て，風下の容積へ $\lvert\dot m_c\rvert (h_{up} + \sigma_c U_c^2)$ が入る．2 つの和は $P_c$．$\dot m_c \to 0$ で両方とも 0 へ連続．
pub fn energy_flows(mdot: f64, h01: f64, h2: f64, sigma: f64, u: f64) -> (f64, f64) {
    let am = mdot.abs();
    let w = sigma * u * u;
    if mdot >= 0.0 {
        (-am * h01, am * (h01 + w)) // E-C07
    } else {
        (am * (h2 + w), -am * h2) // E-C07（逆流：風上は出口の容積）
    }
}

/// 入口の組成（10 種と燃料の蒸気のモル数 [mol/kg]）．
pub(crate) fn inlet_moles(rg: &RealGas, t: f64, rho: f64, y: &[f64; NY], warm: &mut Warm) -> Result<([f64; NS], f64), ThermoFail> {
    Ok((rg.composition(t, rho, y, warm)?, y[1].max(0.0) / rg.m_f))
}

/// コンプレッサを置く所（S-20 の手順 1）：入口と出口の容積の番号，設定，過給機の軸の角速度 [rad/s]（この段階では設定の値），流量の初めの値 [kg/s]．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Compressor {
    pub inlet: usize,
    pub outlet: usize,
    pub cfg: CompressorConfig,
    pub omega: f64,
    pub mdot0: f64,
}

/// 容積の間の弁（S-20 の手順 8）：2 つの容積の番号と，有効な面積 $A_v$ [m²]．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VolumeValve {
    pub a: usize,
    pub b: usize,
    pub area: f64,
}

/// 弁の片側の容積の状態：よどみの圧力 [Pa]，温度 [K]，気体定数 [J/(kg·K)]，比熱比．
#[derive(Clone, Copy, Debug)]
pub struct Side {
    pub p: f64,
    pub t: f64,
    pub r: f64,
    pub gamma: f64,
}

/// 弁の流量（E-O01，E-O02．E-G01 と同じ形）：`a` から `b` へ向きを正．上流は圧力の高い側．差圧が 0 の近くでも有限（比を 1 以下に切り，平方根の中は 0 以上）．
pub fn valve_flow(area: f64, a: Side, b: Side) -> f64 {
    let (pa, ta, ra, ga) = (a.p, a.t, a.r, a.gamma);
    let (pb, tb, rb, gb) = (b.p, b.t, b.r, b.gamma);
    if pa >= pb {
        area * pa / (ra * ta).sqrt() * crate::end::psi_fn(ga, (pb / pa).min(1.0))
    } else {
        -area * pb / (rb * tb).sqrt() * crate::end::psi_fn(gb, (pa / pb).min(1.0))
    }
}

// ───────────────────────── タービン（段階 5b．仕様 S-21．E-T01〜E-T10，E-W01〜E-W04） ─────────────────────────

/// タービンの設定（S-21 の手順 7．既定は推定）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TurbineConfig {
    /// 翼車の径 $D_t$ [m]（既定 45 mm）
    pub d_t: f64,
    /// スクロールの出口の絞り $A_n$ [m²]（single-scroll は $2A_n$．既定 $3.5\times10^{-4}$）と翼車の絞り $A_r$ [m²]（既定 $7.0\times10^{-4}$）
    pub a_n: f64,
    pub a_r: f64,
    /// 効率の最大 $\eta_{t,max}$（既定 0.70）と最適の速度比 $\nu_{opt}$（既定 0.65）
    pub eta_max: f64,
    pub nu_opt: f64,
    /// map の基準の温度 [K]（既定 298.15 K．修正回転数 E-T02）
    pub t_ref: f64,
}

impl Default for TurbineConfig {
    fn default() -> Self {
        TurbineConfig { d_t: 0.045, a_n: 3.5e-4, a_r: 7.0e-4, eta_max: 0.70, nu_opt: 0.65, t_ref: 298.15 }
    }
}

impl TurbineConfig {
    /// 設定が正しいか（S-21 のテストの 7）．
    pub fn valid(&self) -> bool {
        let pos = |x: f64| x > 0.0 && x.is_finite();
        pos(self.d_t) && pos(self.a_n) && pos(self.a_r) && pos(self.nu_opt) && pos(self.t_ref) && self.eta_max > 0.0 && self.eta_max <= 1.0
    }
}

/// タービンを置く所（S-21 の手順 1）：入口（よどみ $p_{03}$）と出口（$p_4$）の容積の番号，設定，過給機の軸の角速度 [rad/s]（この段階では設定の値）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Turbine {
    pub inlet: usize,
    pub outlet: usize,
    pub cfg: TurbineConfig,
    pub omega: f64,
}

/// タービンの瞬時の値（S-21 の範囲の 4）．
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct TurbineState {
    /// 流量 $\dot m_t$ [kg/s]（入口 → 出口が正），中間の圧力 $p_m$ [Pa]，膨張比 $\pi_t$（E-T01）
    pub mdot: f64,
    pub p_m: f64,
    pub pi_t: f64,
    /// 修正回転数 [rad/s]（E-T02），周速 [m/s]，等エントロピーの落差 [J/kg]，速度比，効率，仕事率 [W]
    pub n_corr: f64,
    pub u: f64,
    pub dh_s: f64,
    pub nu: f64,
    pub eta: f64,
    pub power: f64,
}

/// Illinois 法（S-02 と同じ．回数の上限 200）：`f(lo) ≥ 0 ≥ f(hi)` の区間の根．
fn illinois(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> Option<f64> {
    let (mut flo, mut fhi) = (f(lo), f(hi));
    if !(flo.is_finite() && fhi.is_finite()) || flo * fhi > 0.0 {
        return None;
    }
    if flo == 0.0 {
        return Some(lo);
    }
    if fhi == 0.0 {
        return Some(hi);
    }
    let mut side = 0i8;
    let mut x = lo;
    for _ in 0..200 {
        x = (lo * fhi - hi * flo) / (fhi - flo);
        if !(x > lo.min(hi) && x < lo.max(hi)) {
            x = 0.5 * (lo + hi);
        }
        let fx = f(x);
        if !fx.is_finite() {
            return None;
        }
        if fx == 0.0 || (hi - lo).abs() <= 4.0 * f64::EPSILON * hi.abs().max(lo.abs()) {
            return Some(x);
        }
        if (fx > 0.0) == (flo > 0.0) {
            lo = x;
            flo = fx;
            if side == -1 {
                fhi *= 0.5;
            }
            side = -1;
        } else {
            hi = x;
            fhi = fx;
            if side == 1 {
                flo *= 0.5;
            }
            side = 1;
        }
    }
    Some(x)
}

/// 絞りの流量（E-O02 の形．上流 `p0`，`t0`，下流 `pd`．`pd ≤ p0` で使う）．
fn nozzle(area: f64, p0: f64, t0: f64, r: f64, g: f64, pd: f64) -> f64 {
    area * p0 / (r * t0).sqrt() * crate::end::psi_fn(g, (pd / p0).min(1.0))
}

/// single-scroll の流量（E-T07，E-T10）：中間の圧力 $p_m$ を，スクロールの絞り（$2A_n$）と翼車の絞り（$A_r$）の流量が等しいことから求める．
/// `inl` は入口の容積（よどみ），`out` は出口の容積．返すのは $(\dot m_t, p_m)$．求まらなければ `None`（S-21 の手順 2）．
pub fn turbine_flow(c: &TurbineConfig, inl: Side, out: Side) -> Option<(f64, f64)> {
    let (p03, p4) = (inl.p, out.p);
    if p03 == p4 {
        return Some((0.0, p03)); // 膨張比 1：流量 0（K-08）
    }
    if p03 > p4 {
        // 順流：気体は入口の値．残差 = 絞りの流量 − 翼車の流量（p_m について減る．p_m = p4 で 0 以上，p_m = p03 で 0 以下）
        let (r, g, t) = (inl.r, inl.gamma, inl.t);
        let f = |pm: f64| nozzle(2.0 * c.a_n, p03, t, r, g, pm) - nozzle(c.a_r, pm, t, r, g, p4); // E-T10，E-T07
        let pm = illinois(f, p4, p03)?;
        Some((nozzle(c.a_r, pm, t, r, g, p4), pm)) // E-T07
    } else {
        // 逆流：気体は出口の値（風上）．出口 → 翼車 → 中間 → スクロール → 入口．残差 = 翼車の流量 − 絞りの流量（p_m = p03 で 0 以上，p_m = p4 で 0 以下）
        let (r, g, t) = (out.r, out.gamma, out.t);
        let f = |pm: f64| nozzle(c.a_r, p4, t, r, g, pm) - nozzle(2.0 * c.a_n, pm, t, r, g, p03); // E-T07，E-T10（逆向き）
        let pm = illinois(f, p03, p4)?;
        Some((-nozzle(c.a_r, p4, t, r, g, pm), pm))
    }
}

/// twin-scroll の流量（E-W01〜E-W04．S-21 の範囲の 3．部品として置くのは R-29）：2 つのスクロールの入口 `s1`，`s2`，出口 `out`，共通の空間の温度 `t_m`．
/// 返すのは $(\dot m_1, \dot m_2, \dot m_r, p_m)$．
pub fn twin_flow(c: &TurbineConfig, s1: Side, s2: Side, out: Side, t_m: f64) -> Option<(f64, f64, f64, f64)> {
    let scroll = |s: Side, pm: f64| if s.p >= pm { nozzle(c.a_n, s.p, s.t, s.r, s.gamma, pm) } else { -nozzle(c.a_n, pm, t_m, s.r, s.gamma, s.p) }; // E-W01，E-W02
    let rotor = |pm: f64| if pm >= out.p { nozzle(c.a_r, pm, t_m, s1.r, s1.gamma, out.p) } else { -nozzle(c.a_r, out.p, out.t, out.r, out.gamma, pm) }; // E-W03
    let f = |pm: f64| scroll(s1, pm) + scroll(s2, pm) - rotor(pm); // E-W04（p_m について減る）
    let lo = s1.p.min(s2.p).min(out.p);
    let hi = s1.p.max(s2.p).max(out.p);
    if lo == hi {
        return Some((0.0, 0.0, 0.0, lo));
    }
    let pm = illinois(f, lo, hi)?;
    Some((scroll(s1, pm), scroll(s2, pm), rotor(pm), pm))
}

/// 等エントロピーの落差（E-T03）．比熱が一定の気体は閉じた形．6 成分の気体は入口の組成を凍結し，$s^\circ(T_{4s}) = s^\circ(T_{03}) + R\ln(p_4/p_{03})$ を
/// $T_{4s} \in [T_{MIN}, T_{03}]$ で Illinois 法で解く．$T_{4s}$ が $T_{MIN}$ を下回る（熱物性の多項式の範囲の外）なら誤り（S-21 の手順 3．利用者の指摘）．
pub fn isentropic_drop(t03: f64, p03: f64, p4: f64, gas: &crate::Gas, real: Option<(&RealGas, &[f64; NS], f64)>) -> Result<f64, ThermoFail> {
    if p03 <= p4 {
        return Ok(0.0); // E-T03
    }
    match real {
        None => {
            let cp = gas.gamma * gas.r / (gas.gamma - 1.0);
            Ok(cp * t03 * (1.0 - (p4 / p03).powf((gas.gamma - 1.0) / gas.gamma))) // E-T03
        }
        Some((rg, n, nf)) => {
            let r = RU * (n.iter().sum::<f64>() + nf);
            let (h03, s03) = rg.frozen_hs(n, nf, t03);
            let target = s03 + r * (p4 / p03).ln();
            let f = |t: f64| rg.frozen_hs(n, nf, t).1 - target; // t について増える
            let tmin = crate::thermo::T_MIN;
            if f(tmin) > 0.0 {
                return Err(ThermoFail::OutOfRange); // T4s < T_MIN
            }
            let t4s = illinois(|t| -f(t), tmin, t03).ok_or(ThermoFail::OutOfRange)?;
            let dh = h03 - rg.frozen_hs(n, nf, t4s).0;
            if dh.is_finite() && dh >= 0.0 {
                Ok(dh)
            } else {
                Err(ThermoFail::OutOfRange)
            }
        }
    }
}

/// 効率（E-T04〜E-T06）：$C_s = \sqrt{2\Delta h_s}$，$\nu = U/C_s$．$\Delta h_s \le 0$ か $C_s$ が 0 なら効率 0（速度比を作らない．$\Pi_t \to 1^+$ で効率は 0 以上，
/// 仕事率 $\eta_t\dot m_t\Delta h_s$ は $\Delta h_s$ とともに 0 へ近づく．利用者の指摘）．返すのは $(\nu, \eta_t)$．
pub fn turbine_efficiency(c: &TurbineConfig, u: f64, dh_s: f64) -> (f64, f64) {
    let cs = if dh_s > 0.0 { (2.0 * dh_s).sqrt() } else { 0.0 }; // E-T04
    if cs.is_nan() || cs <= 0.0 {
        return (f64::INFINITY, 0.0);
    }
    let nu = u / cs; // E-T06
    let x = (nu - c.nu_opt) / c.nu_opt;
    let eta = c.eta_max * (1.0 - x * x); // E-T06
    (nu, if eta.is_finite() { eta.max(0.0) } else { 0.0 })
}

/// タービンの容積へのエネルギーの流れ（E-T08，E-T09．`eq-volume.md` の冒頭）：入口の容積へ入る数と出口の容積へ入る数 [W]．和はいつも $-P_t$．
pub fn turbine_energy(mdot: f64, h03: f64, h4: f64, power: f64) -> (f64, f64) {
    if mdot >= 0.0 {
        (-mdot * h03, mdot * h03 - power) // E-T09
    } else {
        (-mdot * h4, mdot * h4) // E-T09（逆向き：等エンタルピー．P_t = 0）
    }
}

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
    /// slip factor $\sigma_c$（流量 0 のときの仕事の係数．既定 0.85）
    pub sigma: f64,
    /// 仕事の係数が流量係数とともに下がる傾き $k_\lambda$（E-C12．既定 0＝流量によらない）
    pub k_lambda: f64,
    /// 気体の柱の等価な長さ $L_c$ [m]（既定 0.3）と断面積 $A_c$ [m²]（既定 $1.0\times10^{-3}$）
    pub l_c: f64,
    pub a_c: f64,
    /// map の基準の温度 [K] と圧力 [Pa]（既定 298.15 K，101.325 kPa）
    pub t_ref: f64,
    pub p_ref: f64,
}

impl Default for CompressorConfig {
    fn default() -> Self {
        CompressorConfig { d_c: 0.052, psi_0: 1.04, h: 0.03, w: 0.03, sigma: 0.85, k_lambda: 0.0, l_c: 0.3, a_c: 1.0e-3, t_ref: 298.15, p_ref: 101_325.0 }
    }
}

impl CompressorConfig {
    /// 設定が正しいか（S-20 のテストの 8）．
    pub fn valid(&self) -> bool {
        let pos = |x: f64| x > 0.0 && x.is_finite();
        pos(self.d_c) && pos(self.l_c) && pos(self.a_c) && pos(self.sigma) && pos(self.w) && pos(self.t_ref) && pos(self.p_ref) && self.h >= 0.0 && self.h.is_finite() && self.psi_0 >= 0.0 && self.psi_0.is_finite() && self.k_lambda >= 0.0 && self.k_lambda.is_finite() && self.efficiency_below_one()
    }

    /// 揚程係数が正の全部の流量係数で $\Psi_c \lt 2\lambda_c$（$\eta_c \lt 1$）か（S-20 の手順 7 の 1．効率は流量係数だけの関数）．
    fn efficiency_below_one(&self) -> bool {
        // 逆流の側：λ_c = σ_c，Ψ_c ≤ Ψ_0 + 2H
        if self.psi_0 + 2.0 * self.h >= 2.0 * self.sigma {
            return false;
        }
        // 順流の側：Ψ_c が 0 になる流量係数までの細かい格子と，2λ_c − Ψ_c の停留点
        let below = |phi: f64| {
            let psi = head_coeff(phi, self);
            psi <= 0.0 || psi < 2.0 * work_coeff(phi, self)
        };
        let mut top = 2.0 * self.w;
        for _ in 0..200 {
            if head_coeff(top, self) <= 0.0 {
                break;
            }
            top *= 1.5;
        }
        let n = 8192;
        let stationary = self.w * (1.0 + (1.0 + 4.0 * self.k_lambda * self.w / (3.0 * self.h)).sqrt());
        (0..=n).all(|k| below(top * k as f64 / n as f64)) && (!stationary.is_finite() || below(stationary))
    }
}

/// E-C12：仕事の係数 $\lambda_c$（翼車がする仕事 ÷ 周速の 2 乗）．
pub fn work_coeff(phi: f64, c: &CompressorConfig) -> f64 {
    stub!();
    if c.k_lambda == 0.0 {
        return c.sigma;
    }
    (c.sigma - c.k_lambda * phi.max(0.0)).max(0.0) // E-C12
}

/// E-C04：効率 $\eta_c = \Psi_c/(2\lambda_c)$（出力．$\lambda_c = 0$ のときは 0）．
pub fn efficiency(phi: f64, c: &CompressorConfig) -> f64 {
    let lam = work_coeff(phi, c);
    if lam > 0.0 {
        head_coeff(phi, c) / (2.0 * lam) // E-C04
    } else {
        0.0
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
    /// 効率 $\eta_c = \Psi_c/(2\lambda_c)$（E-C04．出力）
    pub eta: f64,
    /// 動力 $P_c$ [W]（E-C08）
    pub power: f64,
    /// 修正流量 [kg/s] と修正回転数 [rad/s]（E-C01，E-C02）
    pub mdot_corr: f64,
    pub n_corr: f64,
    /// 周速 $U_c$ [m/s]
    pub u: f64,
    /// トルク $\tau_c$ [N·m]（S-22 の手順 1 の 1）
    pub torque: f64,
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
/// 風上の容積から $\lvert\dot m_c\rvert h_{up}$ が出て，風下の容積へ $\lvert\dot m_c\rvert (h_{up} + \lambda_c U_c^2)$ が入る（`lam` は仕事の係数 $\lambda_c$．E-C12）．2 つの和は $P_c$．$\dot m_c \to 0$ で両方とも 0 へ連続．
pub fn energy_flows(mdot: f64, h01: f64, h2: f64, lam: f64, u: f64) -> (f64, f64) {
    let am = mdot.abs();
    let w = lam * u * u;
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
    /// twin-scroll のスクロール 2 の入口の容積（S-24）．`None` なら single-scroll
    pub inlet2: Option<usize>,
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
    /// トルク $\tau_t$ [N·m]（S-22 の手順 1 の 2）
    pub torque: f64,
    /// twin-scroll の評価（S-24．single-scroll なら None）
    pub twin: Option<TwinEval>,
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

// ───────────────────────── 過給機の軸，過給圧の制御，簡易計算（段階 5c．仕様 S-22．E-S01，E-B01，E-B02，E-M01〜E-M03） ─────────────────────────

/// コンプレッサのトルク $\tau_c = P_c/\omega_{tc} = \lvert\dot m_c\rvert\lambda_c (D_c/2)^2\omega_{tc}$（E-C08，E-C09 を $\omega_{tc}$ で割った形．S-22 の手順 1 の 1）．
pub fn compressor_torque(c: &CompressorConfig, mdot: f64, lam: f64, omega: f64) -> f64 {
    let r = 0.5 * c.d_c;
    mdot.abs() * lam * r * r * omega // E-S01（τ_c）
}

/// タービンのトルク $\tau_t = P_t/\omega_{tc} = \eta_{t,max}\max(2/\nu_{opt} - \nu/\nu_{opt}^2, 0)\,\tfrac14 D_t C_s\,\dot m_t$（E-T06 の $\eta_t/\nu$ を開き，
/// $\Delta h_s/C_s = C_s/2$ で約分した形．$\omega_{tc}$ でも $C_s$ でも割らない．S-22 の手順 1 の 2．利用者の指摘）．落差が 0 以下か逆流なら 0．
pub fn turbine_torque(c: &TurbineConfig, omega: f64, mdot: f64, dh_s: f64) -> f64 {
    if dh_s <= 0.0 || dh_s.is_nan() || mdot <= 0.0 {
        return 0.0;
    }
    let cs = (2.0 * dh_s).sqrt(); // E-T04
    let nu = 0.5 * c.d_t * omega / cs; // E-T05，E-T06（cs > 0）
    let g = (2.0 / c.nu_opt - nu / (c.nu_opt * c.nu_opt)).max(0.0);
    c.eta_max * g * 0.25 * c.d_t * cs * mdot // E-S01（τ_t）
}

/// 過給機の軸（S-22 の手順 1）：共にするコンプレッサとタービンの番号，慣性モーメント $I_{tc}$ [kg·m²]（既定 $3.0\times10^{-5}$），機械効率 $\eta_m$（既定 0.95），角速度の初めの値 [rad/s]．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Shaft {
    pub compressor: usize,
    pub turbine: usize,
    pub i_tc: f64,
    pub eta_m: f64,
    pub omega0: f64,
}

impl Shaft {
    pub const I_TC: f64 = 3.0e-5;
    pub const ETA_M: f64 = 0.95;
    pub fn valid(&self) -> bool {
        self.i_tc > 0.0 && self.i_tc.is_finite() && self.eta_m > 0.0 && self.eta_m <= 1.0 && self.omega0 >= 0.0 && self.omega0.is_finite()
    }
}

/// E-S01：軸の角速度の右辺 $d\omega_{tc}/dt = (\eta_m\tau_t - \tau_c)/I_{tc}$．$\omega_{tc} \le 0$ で負なら 0（逆に回らない）．
pub fn shaft_rate(s: &Shaft, omega: f64, tau_t: f64, tau_c: f64) -> f64 {
    let k = (s.eta_m * tau_t - tau_c) / s.i_tc; // E-S01
    if omega <= 0.0 && k < 0.0 {
        0.0
    } else {
        k
    }
}

/// 過給圧の制御（S-22 の手順 2）：サージタンクの容積の番号，ウェイストゲートの弁の番号，目標 $p_{target}$ [Pa]（既定 150 kPa），面積の最大 $A_{wg,max}$ [m²]（既定 $3.0\times10^{-4}$），
/// ゲイン $k_{wg}$（既定 0.5），制御の入／切（切れば面積は設定のまま．過給圧だけ記録する）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BoostControl {
    pub volume: usize,
    pub valve: usize,
    /// twin-scroll の 2 つ目のウェイストゲートの弁（S-24 の手順 7 の 2）．あれば 2 つを同じ面積で動かし，その和を $A_{wg}$ とする
    pub valve2: Option<usize>,
    pub p_target: f64,
    pub a_max: f64,
    pub k_wg: f64,
    pub on: bool,
    /// 比例のゲイン $k_p$（既定 0＝積分だけ．E-B03）
    pub k_p: f64,
    /// 過給圧の制御を働かせる，スロットルの開口の比の下限 $\psi_{wg}$（既定 0＝いつも制御する．E-B02，E-B03）と，スロットルの管端（管の番号と，左の端か．`None` なら開口の比を 1 とみなす）
    pub psi_wg: f64,
    pub throttle: Option<(usize, bool)>,
}

impl BoostControl {
    pub const P_TARGET: f64 = 150.0e3;
    pub const A_MAX: f64 = 3.0e-4;
    pub const K_WG: f64 = 0.5;
    /// 積分だけの制御（比例のゲイン 0，下限 0）の設定．
    pub fn integral(volume: usize, valve: usize, valve2: Option<usize>, p_target: f64, a_max: f64, k_wg: f64, on: bool) -> Self {
        BoostControl { volume, valve, valve2, p_target, a_max, k_wg, on, k_p: 0.0, psi_wg: 0.0, throttle: None }
    }
}

/// E-B02：ウェイストゲートの面積の，積分の状態の 1 サイクル分の更新（上下限で切る．切った値を状態にする）．スロットルの開口の比 `psi` が下限より小さければ動かさない．
pub fn wastegate_update(a_i: f64, c: &BoostControl, p_boost: f64, psi: f64) -> f64 {
    if psi < c.psi_wg {
        return a_i; // E-B02
    }
    (a_i + c.k_wg * c.a_max * (p_boost - c.p_target) / c.p_target).clamp(0.0, c.a_max) // E-B02
}

/// E-B03：ウェイストゲートの面積（更新した後の積分の状態 `a_i` に，比例の項を足す）．スロットルの開口の比 `psi` が下限より小さければ開け切る．
pub fn wastegate_area(a_i: f64, c: &BoostControl, p_boost: f64, psi: f64) -> f64 {
    if psi < c.psi_wg {
        return c.a_max; // E-B03
    }
    (a_i + c.k_p * c.a_max * (p_boost - c.p_target) / c.p_target).clamp(0.0, c.a_max) // E-B03
}

/// 1 サイクルの記録（S-22 の手順 2，4）：過給圧 $\bar p_{boost}$（E-B01），区切りで更新した後のウェイストゲートの面積，区切りの軸の角速度（軸が無ければ NaN）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BoostRecord {
    pub p_boost: f64,
    pub a_wg: f64,
    pub omega: f64,
}

/// K-12 の窓のサイクルの数．
pub const STEADY_WINDOW: usize = 10;

/// K-12：過給機の周期定常の始まり．直近 10 サイクル（`k − 9..=k`）の $\omega_{tc}$ の振れ幅（最大 − 最小）が $\varepsilon\,\omega_{tc,k}$ 以下，かつ $A_{wg}$ の振れ幅が
/// $\varepsilon A_{max}$ 以下になる最初の $k$（S-22 の手順 4 の 3．R-18 の判定は呼ぶ側で合わせる）．
pub fn turbo_steady(omega: &[f64], a: &[f64], a_max: f64, eps: f64) -> Option<usize> {
    let n = omega.len().min(a.len());
    let spread = |x: &[f64]| x.iter().cloned().fold(f64::NEG_INFINITY, f64::max) - x.iter().cloned().fold(f64::INFINITY, f64::min);
    (STEADY_WINDOW - 1..n).find(|&k| {
        let r = k + 1 - STEADY_WINDOW..=k;
        spread(&omega[r.clone()]) <= eps * omega[k].abs() && spread(&a[r]) <= eps * a_max
    })
}

/// 簡易計算の入力（S-22 の手順 4 の 1．比熱が一定の気体で平均の量を使う）．
#[derive(Clone, Copy, Debug)]
pub struct SimpleInput {
    pub comp: CompressorConfig,
    pub turb: TurbineConfig,
    pub eta_m: f64,
    pub a_wg_max: f64,
    /// コンプレッサの入口（大気）とタービンの出口の圧力 [Pa]，入口の温度 [K]
    pub p01: f64,
    pub t01: f64,
    pub p4: f64,
    /// タービンの入口の温度（設定．既定 1100 K）
    pub t03: f64,
    pub p_target: f64,
    /// 体積効率（サージタンクの密度に対する値．既定 0.95），行程容積の合計 [m³]，回転数 [rpm]，当量比，量論の空燃比
    pub eta_v: f64,
    pub v_d: f64,
    pub rpm: f64,
    pub phi: f64,
    pub af_st: f64,
    pub gas: crate::Gas,
    /// サージタンクの温度 [K]（インタークーラがあれば，その壁温．`None` ならコンプレッサの出口の温度．S-22 の手順 4 の 1）
    pub t_st: Option<f64>,
}

/// 簡易計算の解（K-10）．`solved` が偽なら既定の出発点（120 000 rpm，$A_{max}/2$）．`reachable` が偽なら目標に届かない（$A_{wg} = 0$）．
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SimpleResult {
    pub omega: f64,
    pub a_wg: f64,
    pub p03: f64,
    pub p_boost: f64,
    pub mdot_c: f64,
    pub mdot_f: f64,
    pub mdot_t: f64,
    pub mdot_wg: f64,
    pub solved: bool,
    pub reachable: bool,
}

/// 既定の出発点の回転数 [rpm]（S-22 の手順 4 の 1 の 4）．
pub const START_RPM: f64 = 120_000.0;

impl SimpleInput {
    /// 機関が吸う空気の平均の流量（サージタンクの温度は，インタークーラがあればその壁温，無ければコンプレッサの出口 $T_{01} + \lambda_c U_c^2/c_p$．S-22 の手順 4 の 1）．
    pub fn mdot_air(&self, p_boost: f64, omega: f64) -> f64 {
        let u = tip_speed(self.comp.d_c, omega);
        // インタークーラが無いときの出口の温度は，その流量係数の仕事の係数で（E-C12．λ_c が流量によるので，流量の固定点を数回まわす）
        let t2 = match self.t_st {
            Some(t) => t,
            None => {
                let rho01 = self.p01 / (self.gas.r * self.t01);
                let k = self.eta_v * p_boost / self.gas.r * self.v_d * self.rpm / 60.0 / 2.0;
                let mut t2 = self.t01 + self.comp.sigma * u * u / self.gas.cp();
                if self.comp.k_lambda != 0.0 {
                    for _ in 0..8 {
                        let lam = work_coeff(flow_coeff(k / t2, rho01, self.comp.d_c, u), &self.comp);
                        t2 = self.t01 + lam * u * u / self.gas.cp();
                    }
                }
                t2
            }
        };
        self.eta_v * p_boost / (self.gas.r * t2) * self.v_d * self.rpm / 60.0 / 2.0
    }
    /// コンプレッサの定常の圧力比（E-C03，E-C06，E-C10，E-C11）．
    pub fn pi_c(&self, omega: f64, mdot: f64) -> f64 {
        let u = tip_speed(self.comp.d_c, omega);
        let phi = flow_coeff(mdot, self.p01 / (self.gas.r * self.t01), self.comp.d_c, u);
        let head = head_coeff(phi, &self.comp) * 0.5 * u * u;
        pressure_ratio(head, self.t01, &self.gas, None).unwrap_or(f64::NAN)
    }
    /// コンプレッサの動力（E-C08）．
    pub fn p_c(&self, omega: f64, mdot: f64) -> f64 {
        let u = tip_speed(self.comp.d_c, omega);
        let lam = work_coeff(flow_coeff(mdot, self.p01 / (self.gas.r * self.t01), self.comp.d_c, u), &self.comp);
        mdot.abs() * lam * u * u // E-C08
    }
    fn side(&self, p: f64) -> Side {
        Side { p, t: self.t03, r: self.gas.r, gamma: self.gas.gamma }
    }
    /// タービンの流量と仕事率（E-T03〜E-T08，E-T10．出口は $p_4$，同じ温度）．
    pub fn turbine(&self, omega: f64, p03: f64) -> (f64, f64) {
        let Some((m, _)) = turbine_flow(&self.turb, self.side(p03), self.side(self.p4)) else { return (f64::NAN, f64::NAN) };
        let dh = isentropic_drop(self.t03, p03, self.p4, &self.gas, None).unwrap_or(0.0);
        let (_, eta) = turbine_efficiency(&self.turb, 0.5 * self.turb.d_t * omega, dh);
        (m, if m > 0.0 { eta * m * dh } else { 0.0 })
    }
    /// ウェイストゲートの面積あたりの流量（E-G01．$p_{03} \ge p_4$）．
    pub fn wg_per_area(&self, p03: f64) -> f64 {
        valve_flow(1.0, self.side(p03), self.side(self.p4))
    }
    /// 過給圧 `p_b` を作る回転数（コンプレッサの map．低い回転数から上げて最初に圧力比が届く所）．
    fn omega_for(&self, p_b: f64) -> Option<f64> {
        let g = |w: f64| self.pi_c(w, self.mdot_air(p_b, w)) - p_b / self.p01;
        let mut w = 500.0;
        if g(w).is_nan() || g(w) >= 0.0 {
            return None;
        }
        while w < 3.5e4 {
            let w2 = w * 1.05;
            if g(w2) >= 0.0 {
                return illinois(|x| -g(x), w, w2);
            }
            w = w2;
        }
        None
    }
    /// 圧力 `p03` を，ある単調な関数 `f`（p03 とともに増える）が 0 になる所として，$p_4$ の少し上から探す．
    fn p03_where(&self, f: impl Fn(f64) -> f64) -> Option<f64> {
        let mut p = self.p4 * (1.0 + 1e-9);
        if f(p).is_nan() || f(p) >= 0.0 {
            return None;
        }
        while p < 20.0 * self.p4 {
            let p2 = p * 1.05;
            if f(p2) >= 0.0 {
                return illinois(|x| -f(x), p, p2);
            }
            p = p2;
        }
        None
    }
    /// 簡易計算（E-M01〜E-M03．S-22 の手順 4 の 1）．
    pub fn solve(&self) -> SimpleResult {
        let start = SimpleResult { omega: START_RPM * std::f64::consts::PI / 30.0, a_wg: 0.5 * self.a_wg_max, solved: false, ..Default::default() };
        let at = |p_b: f64| -> Option<(f64, f64, f64)> {
            let w = self.omega_for(p_b)?;
            let mc = self.mdot_air(p_b, w);
            Some((w, mc, mc * self.phi / self.af_st))
        };
        // 目標の過給圧で
        let Some((w, mc, mf)) = at(self.p_target) else { return start };
        let pc = self.p_c(w, mc);
        let Some(p03) = self.p03_where(|p| self.eta_m * self.turbine(w, p).1 - pc) else { return start }; // E-M01
        let (mt, _) = self.turbine(w, p03);
        let mwg = mc + mf - mt; // E-M02
        let a = mwg / self.wg_per_area(p03);
        if a >= 0.0 {
            // E-M03（目標に届く）
            return SimpleResult { omega: w, a_wg: a.min(self.a_wg_max), p03, p_boost: self.p_target, mdot_c: mc, mdot_f: mf, mdot_t: mt, mdot_wg: mwg, solved: true, reachable: true };
        }
        // 目標に届かない：A_wg = 0 として，過給圧を目標より下で解き直す（E-M03）
        let resid = |p_b: f64| -> f64 {
            let Some((w, mc, mf)) = at(p_b) else { return f64::NAN };
            let Some(p03) = self.p03_where(|p| self.turbine(w, p).0 - (mc + mf)) else { return f64::NAN };
            self.eta_m * self.turbine(w, p03).1 - self.p_c(w, mc) // E-M01，E-M02（A_wg = 0）
        };
        let lo = self.p01 * 1.001;
        let Some(pb) = illinois(resid, lo, self.p_target) else { return start };
        let Some((w, mc, mf)) = at(pb) else { return start };
        let Some(p03) = self.p03_where(|p| self.turbine(w, p).0 - (mc + mf)) else { return start };
        let (mt, _) = self.turbine(w, p03);
        SimpleResult { omega: w, a_wg: 0.0, p03, p_boost: pb, mdot_c: mc, mdot_f: mf, mdot_t: mt, mdot_wg: 0.0, solved: true, reachable: false }
    }
}

// ───────────────────────── インタークーラ（段階 5d．仕様 S-23．E-IC01） ─────────────────────────

/// インタークーラの記録の設定（S-23 の手順 3，4）：中心部の管の番号，入口と出口のタンク（容積）の番号，壁温 [K]．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IcProbe {
    pub pipe: usize,
    pub tank_in: usize,
    pub tank_out: usize,
    pub tw: f64,
}

/// 1 サイクルの記録（S-23 の手順 3，4）：冷却の効率（「無い」なら None），入口と出口の質量流量で重みを付けた平均の温度 [K]，
/// 入口と出口のタンクの圧力の脈動の振幅（最大 − 最小）[Pa]，タンクの間の圧力の差の時間の平均 [Pa]．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IcRecord {
    pub eps: Option<f64>,
    pub t_in: Option<f64>,
    pub t_out: Option<f64>,
    pub dp_in: f64,
    pub dp_out: f64,
    pub dp_core: f64,
}

/// E-IC01：冷却の効率．入口か出口の平均が「無い」か，入口の温度が壁温の近く（1 K 未満）なら None．
pub fn ic_efficiency(t_in: Option<f64>, t_out: Option<f64>, tw: f64) -> Option<f64> {
    let (a, b) = (t_in?, t_out?);
    if (a - tw).abs() < 1.0 {
        return None;
    }
    let e = (a - b) / (a - tw); // E-IC01
    e.is_finite().then_some(e)
}

// ───────────────────────── twin-scroll（段階 5e．仕様 S-24．E-W01〜E-W09） ─────────────────────────

/// twin-scroll の入口の 1 つ（容積）の状態：よどみの値と全 enthalpy [J/kg]，質量分率，凍結した組成（10 種と燃料の蒸気のモル数 [mol/kg]．比熱が一定の気体では使わない）．
#[derive(Clone, Copy, Debug)]
pub struct ScrollIn {
    pub side: Side,
    pub h: f64,
    pub y: [f64; NY],
    pub n: [f64; NS],
    pub nf: f64,
}

/// 共通の空間の状態（E-W05）：全 enthalpy，温度，質量分率，凍結した組成．入る流れが無いときは前の値のまま．
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CommonSpace {
    pub h: f64,
    pub t: f64,
    pub y: [f64; NY],
    pub n: [f64; NS],
    pub nf: f64,
}

/// twin-scroll の 1 回の評価の結果：スクロール 1，2 と翼車の流量，中間の圧力，共通の空間，スクロールごとの落差，仕事率，トルク，反復の回数．
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct TwinEval {
    pub m1: f64,
    pub m2: f64,
    pub mr: f64,
    pub pm: f64,
    pub cs: CommonSpace,
    pub dh1: f64,
    pub dh2: f64,
    pub power: f64,
    pub torque: f64,
    pub iters: usize,
}

/// twin-scroll の流量の組（スクロール 1，2，翼車，中間の圧力）．
type Flows = (f64, f64, f64, f64);

/// E-W05：共通の空間へ入る流れ（順流のスクロールと，逆流の翼車）の質量の重みの平均．入る流れが無ければ `None`（前の値のまま）．
fn mix(m1: f64, m2: f64, mr: f64, s1: &ScrollIn, s2: &ScrollIn, out: &ScrollIn) -> Option<(f64, [f64; NY], [f64; NS], f64)> {
    let ins = [(m1.max(0.0), s1), (m2.max(0.0), s2), ((-mr).max(0.0), out)];
    let tot: f64 = ins.iter().map(|x| x.0).sum();
    if tot <= 0.0 {
        return None;
    }
    let h = ins.iter().map(|(m, s)| m * s.h).sum::<f64>() / tot; // E-W05
    let y = std::array::from_fn(|k| ins.iter().map(|(m, s)| m * s.y[k]).sum::<f64>() / tot);
    let n = std::array::from_fn(|k| ins.iter().map(|(m, s)| m * s.n[k]).sum::<f64>() / tot);
    let nf = ins.iter().map(|(m, s)| m * s.nf).sum::<f64>() / tot;
    Some((h, y, n, nf))
}

/// E-W08 の仕事率と，S-22 の形に開いたトルク（スクロールごとの和）．翼車が逆流（$\dot m_r \le 0$）なら 0（S-24 の手順 4．利用者の指摘）．
fn twin_power(c: &TurbineConfig, omega: f64, m: [f64; 2], mr: f64, dh: [f64; 2]) -> (f64, f64) {
    let sum_in: f64 = m.iter().filter(|&&x| x > 0.0).sum();
    if mr <= 0.0 || sum_in <= 0.0 {
        return (0.0, 0.0);
    }
    let frac = mr / sum_in; // E-W08 の max(ṁ_r, 0)/Σ ṁ_j
    let u = 0.5 * c.d_t * omega;
    let (mut p, mut t) = (0.0, 0.0);
    for k in 0..2 {
        if m[k] > 0.0 && dh[k] > 0.0 {
            let (_, eta) = turbine_efficiency(c, u, dh[k]);
            p += eta * m[k] * frac * dh[k]; // E-W08
            t += turbine_torque(c, omega, m[k] * frac, dh[k]);
        }
    }
    (p, t)
}

/// twin-scroll の 1 回の評価（S-24 の手順 2〜4）：流量と共通の空間の不動点の反復（$\lvert\Delta T_m\rvert \le 10^{-12} T_m$．回数の上限 50），落差，仕事率．
/// `temp` は共通の空間の全 enthalpy と組成から温度を出す（凍結した組成．比熱が一定の気体は $H/c_p$）．`drop` はスクロールの落差（E-W06，E-W07）．
pub fn twin_eval(
    c: &TurbineConfig,
    omega: f64,
    ins: [&ScrollIn; 3],
    prev: &CommonSpace,
    temp: impl Fn(f64, &[f64; NS], f64) -> Result<f64, ThermoFail>,
    drop: impl Fn(&ScrollIn) -> Result<f64, ThermoFail>,
) -> Result<TwinEval, ThermoFail> {
    let [s1, s2, out] = ins;
    // 1 回の評価：温度 t_m で流量を求め，入る流れから共通の空間を作る
    let once = |t_m: f64| -> Result<(Flows, CommonSpace), ThermoFail> {
        let f = twin_flow(c, s1.side, s2.side, out.side, t_m).ok_or(ThermoFail::OutOfRange)?; // E-W01〜E-W04
        let next = match mix(f.0, f.1, f.2, s1, s2, out) {
            Some((h, y, n, nf)) => CommonSpace { h, t: temp(h, &n, nf)?, y, n, nf },
            None => *prev, // E-W05（入る流れが無ければ前の値のまま）
        };
        Ok((f, next))
    };
    let mut cs = *prev;
    let mut res = None;
    for it in 1..=50 {
        let (f, next) = once(cs.t)?;
        let done = (next.t - cs.t).abs() <= 1e-12 * cs.t;
        cs = next;
        if done {
            res = Some((f.0, f.1, f.2, f.3, it));
            break;
        }
    }
    if res.is_none() {
        // 流量がほぼ 0 で，反復ごとに流れの向き（入る流れ）が入れ替わると不動点の反復が往復する．混ぜる重みは流量とともに連続に 0 へ近づくので，
        // g(T) = T_m(流量(T)) − T は連続．入る流れの候補の温度の範囲で挟み込む（S-24 の手順 3．承認の後に足した）
        let ts = [s1.side.t, s2.side.t, out.side.t, prev.t];
        let lo = ts.iter().cloned().fold(f64::INFINITY, f64::min) * 0.99;
        let hi = ts.iter().cloned().fold(0.0, f64::max) * 1.01;
        let g = |t: f64| once(t).map(|(_, n)| n.t - t).unwrap_or(f64::NAN);
        let t = illinois(g, lo, hi).ok_or(ThermoFail::OutOfRange)?;
        let (f, next) = once(t)?;
        cs = next;
        res = Some((f.0, f.1, f.2, f.3, 51));
    }
    let (m1, m2, mr, pm, iters) = res.ok_or(ThermoFail::OutOfRange)?;
    let dh = [drop(s1)?, drop(s2)?]; // E-W06，E-W07
    let (power, torque) = twin_power(c, omega, [m1, m2], mr, dh);
    Ok(TwinEval { m1, m2, mr, pm, cs, dh1: dh[0], dh2: dh[1], power, torque, iters })
}

/// 凍結した組成（モル数 `n`，燃料の蒸気 `nf`）で $h(T) = H$ を満たす温度（S-24 の手順 3 の 1）．
pub fn frozen_temperature(rg: &RealGas, n: &[f64; NS], nf: f64, h: f64) -> Result<f64, ThermoFail> {
    illinois(|t| h - rg.frozen_hs(n, nf, t).0, crate::thermo::T_MIN, crate::thermo::T_MAX).ok_or(ThermoFail::OutOfRange)
}

/// twin-scroll の 1 サイクルの記録（S-24 の手順 6）：スクロールごとの逆流した質量 $\int\max(-\dot m_i, 0)\,dt$ と流れた質量 $\int\max(\dot m_i, 0)\,dt$ [kg]．
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct TwinRecord {
    pub rev: [f64; 2],
    pub fwd: [f64; 2],
}

// ───────────────────────── スロットルの動きと再循環弁（段階 5f．仕様 S-25．E-TH01〜E-TH03） ─────────────────────────

/// スロットルの動き（S-25 の手順 1）：管の番号と端（容積につないだ端），動かす前と後の開口の比，動かし始める時刻 [s]，動かす時間 [s]．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ThrottleMove {
    pub pipe: usize,
    pub left: bool,
    pub psi0: f64,
    pub psi1: f64,
    pub t0: f64,
    pub t_th: f64,
}

impl ThrottleMove {
    pub fn valid(&self) -> bool {
        (0.0..=1.0).contains(&self.psi0) && (0.0..=1.0).contains(&self.psi1) && self.t0.is_finite() && self.t_th > 0.0 && self.t_th.is_finite()
    }
}

/// E-TH01：時刻 `t` のスロットルの開口の比（初めと終わりの速さが 0 の 3 次式）．
pub fn throttle_psi(m: &ThrottleMove, t: f64) -> f64 {
    let tau = ((t - m.t0) / m.t_th).clamp(0.0, 1.0);
    if tau >= 1.0 {
        return m.psi1; // 終わりの値をちょうど（ψ0 + (ψ1 − ψ0)·1 の丸めを入れない）
    }
    m.psi0 + (m.psi1 - m.psi0) * tau * tau * (3.0 - 2.0 * tau) // E-TH01
}

/// 再循環弁（S-25 の手順 2）：容積の間の弁の番号（コンプレッサの出口の容積 → 入口の容積），圧力差を測るスロットルの直前の容積とサージタンクの番号，
/// 最大の面積 $A_{rv,max}$ [m²]（既定 $3.0\times10^{-4}$），開く圧力差 $\Delta p_o$（既定 30 kPa）と閉じる圧力差 $\Delta p_c$（既定 10 kPa）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Recirc {
    pub valve: usize,
    pub up: usize,
    pub st: usize,
    pub a_max: f64,
    pub dp_open: f64,
    pub dp_close: f64,
}

impl Recirc {
    pub const A_MAX: f64 = 3.0e-4;
    pub const DP_OPEN: f64 = 30.0e3;
    pub const DP_CLOSE: f64 = 10.0e3;
    /// 設定が正しいか（利用者の指摘：0 ≤ 閉じる圧力差 < 開く圧力差，面積は正）．
    pub fn valid(&self) -> bool {
        self.a_max > 0.0 && self.a_max.is_finite() && self.dp_close >= 0.0 && self.dp_close < self.dp_open && self.dp_open.is_finite()
    }
}

/// E-TH02：再循環弁の開閉（圧力差が $\Delta p_o$ を超えると開き，$\Delta p_c$ を下回ると閉じる．その間は前のまま）．
pub fn recirc_update(open: bool, dp: f64, dp_open: f64, dp_close: f64) -> bool {
    if dp > dp_open {
        true
    } else if dp < dp_close {
        false
    } else {
        open // E-TH02
    }
}

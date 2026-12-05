//! 管端（絞りを介した容器．`docs/model/eq-pipeend.md` の E-E01〜E-E08 と `eq-orifice.md` の E-O01，E-O02）．
//!
//! 座標は「端へ向かう向きが正」（右の端はそのまま，左の端は流速の符号を反転して呼ぶ）．
//! 未知数は管端の圧力 $p_b$ の 1 つ．端のセルと管端の状態を，管の内側へ進む波の曲線
//! （膨張は等エントロピー，圧縮は Rankine–Hugoniot）でつなぎ，絞りの質量の釣り合いを解く．

use crate::flux::{Flux, Prim};
use crate::gas::Gas;
use crate::NY;

/// 管端の外の容器（状態が変わらない容器．大気を含む）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EndConfig {
    /// E-E01：開口の比 $\psi = C_d A_v / A_p$（$0$ は閉端，$1$ は開放端）
    pub psi: f64,
    /// 容器のよどみ圧 $p_{0,J}$ [Pa]
    pub p0: f64,
    /// 容器のよどみ温度 [K]
    pub t0: f64,
    /// 容器の組成（基底の 4 成分）
    pub y0: [f64; NY],
}

impl EndConfig {
    pub fn closed() -> Self {
        EndConfig { psi: 0.0, p0: 101_325.0, t0: 300.0, y0: crate::Y_AIR }
    }
}

/// 管端の解．
#[derive(Clone, Copy, Debug, Default)]
pub struct EndState {
    pub rho_b: f64,
    pub u_b: f64,
    pub p_b: f64,
    /// 面の流束（端へ向かう向きが正の座標）
    pub flux: Flux,
    /// 反復の回数
    pub iters: u32,
    /// $u_b = 0$ になる管端の圧力 $p_b^*$
    pub p_star: f64,
    /// 区間の端を解にしたか（流出が音速を超える所）
    pub at_edge: bool,
}

/// 管端の方程式が解けなかったとき．
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum EndFail {
    /// 管の気体が真空に向かう（波の曲線に解が無い）
    Vacuum,
    /// 反復が決めた回数で止まらなかった
    NotConverged,
    /// 入力か残差が有限でない（NaN など．区間の端を解にして進めない．外部のレビュー 3 の P0-3-1）
    Invalid,
}

/// 反復の上限（S-02 の手順 5．区間を 1e-13 まで縮める約 44 回の半減を，最悪の Newton 3 回と二分法 1 回の繰り返しでも終えられる回数）
const MAX_ITER: u32 = 200;
const U_ROUND: f64 = f64::EPSILON * 0.5;

/// E-O01：臨界の圧力比．
#[inline]
pub fn critical_ratio(g: f64) -> f64 {
    (2.0 / (g + 1.0)).powf(g / (g - 1.0))
}

/// 比熱比だけで決まる値（臨界の圧力比と，チョークしたときの $\Psi$）．管端と合流部の反復の中で同じ比熱比で何度も呼ばれるので，
/// 最後に使った 2 つの比熱比の値を覚えておく（冪を求め直さない．値は求め直したときとビットまで同じ）．
#[inline]
fn psi_consts(g: f64) -> (f64, f64) {
    use std::cell::Cell;
    thread_local! {
        static LAST: Cell<[(u64, f64, f64); 2]> = const { Cell::new([(0, 0.0, 0.0); 2]) };
    }
    LAST.with(|c| {
        let v = c.get();
        let k = g.to_bits();
        if v[0].0 == k {
            return (v[0].1, v[0].2);
        }
        if v[1].0 == k {
            c.set([v[1], v[0]]);
            return (v[1].1, v[1].2);
        }
        let (rc, ch) = (critical_ratio(g), g.sqrt() * (2.0 / (g + 1.0)).powf((g + 1.0) / (2.0 * (g - 1.0))));
        c.set([(k, rc, ch), v[0]]);
        (rc, ch)
    })
}

/// E-O02：圧縮性のオリフィスの流量の関数 $\Psi(r)$（$0 \le r \le 1$ で使う）．
/// 亜臨界の枝は，$r^{2/\gamma} - r^{(\gamma+1)/\gamma} = x^2\,(1 - r^{(\gamma-1)/\gamma})$（$x = r^{1/\gamma}$）の形で求める：
/// $\ell = \ln r$ を `ln_1p(r − 1)` で，$1 - r^{(\gamma-1)/\gamma}$ を `−expm1` で求めるので，$r \to 1$（流れが止まる所）で桁落ちしない．
#[inline]
pub fn psi_fn(g: f64, r: f64) -> f64 {
    let (rc, choked) = psi_consts(g);
    if r > rc {
        let l = (r - 1.0).ln_1p();
        let x = (l / g).exp();
        let d = -((1.0 - 1.0 / g) * l).exp_m1();
        (2.0 * g / (g - 1.0) * x * x * d).max(0.0).sqrt()
    } else {
        choked
    }
}

/// 管の内側へ進む波の関数 $f(p)$（Toro の圧力の関数）と，管端の密度．
#[inline]
fn wave(gas: &Gas, c: &Prim, p: f64) -> (f64, f64) {
    let g = gas.gamma;
    if p > c.p {
        let a = 2.0 / ((g + 1.0) * c.rho);
        let b = (g - 1.0) / (g + 1.0) * c.p;
        let f = (p - c.p) * (a / (p + b)).sqrt();
        let k = (g - 1.0) / (g + 1.0);
        let r = p / c.p;
        (f, c.rho * (r + k) / (k * r + 1.0))
    } else {
        // 膨張波：$r^z$（$z = (\gamma-1)/(2\gamma)$）を 1 回だけ求め，密度の $r^{1/\gamma}$ は $r/(r^z)^2$ とする
        let ac = gas.sound(c.rho, c.p);
        let z = (g - 1.0) / (2.0 * g);
        let r = p / c.p;
        let rz = r.powf(z);
        let f = 2.0 * ac / (g - 1.0) * (rz - 1.0);
        (f, c.rho * r / (rz * rz))
    }
}

/// E-E02（波の曲線），E-E03（管端の密度）：管端の圧力から，管端の流速と密度．`gas` は端のセルの凍結した値，`gv` は容器の凍結した値（Q-05）．
#[inline]
fn boundary(gas: &Gas, gv: &Gas, c: &Prim, e: &EndConfig, p: f64, out: bool) -> (f64, f64) {
    let (f, rho_out) = wave(gas, c, p);
    let u = c.u - f;
    if out {
        (u, rho_out)
    } else {
        // 流入：管端の気体は容器から来る．比全 enthalpy は容器の値（E-E03 の流入の枝）
        let g = gv.gamma;
        let a0sq = g * gv.r * e.t0;
        let absq = a0sq - 0.5 * (g - 1.0) * u * u;
        // 容器のよどみの状態から出せる流速の上限を超える試しの値では，ρ_b = γp/a_b² → ∞ の極限（残差は −∞ に発散する．NaN にしない）
        (u, if absq > 0.0 { g * p / absq } else { f64::INFINITY })
    }
}

/// E-E04〜E-E07：絞りを通る質量の流束（端へ向かう向きが正）．流出は管端のよどみ状態から，流入は容器から．
#[inline]
pub fn throat(gas: &Gas, gv: &Gas, e: &EndConfig, rho_b: f64, u_b: f64, p_b: f64, out: bool) -> f64 {
    if out {
        let (ps, ts) = stagnation(gas, rho_b, u_b, p_b);
        e.psi * ps / (gas.r * ts).sqrt() * psi_fn(gas.gamma, (e.p0 / ps).min(1.0))
    } else {
        -e.psi * e.p0 / (gv.r * e.t0).sqrt() * psi_fn(gv.gamma, (p_b / e.p0).min(1.0))
    }
}

/// E-E06：質量の釣り合いの残差 $G(p_b) = \rho_b u_b - \psi\rho_t u_t$ と，丸めの目安の大きさ．
#[inline]
fn residual<T: Fn(&Gas, &Gas, &EndConfig, f64, f64, f64, bool) -> f64>(gas: &Gas, gv: &Gas, c: &Prim, e: &EndConfig, p: f64, out: bool, th: &T) -> (f64, f64) {
    let (u, rho) = boundary(gas, gv, c, e, p, out);
    let mb = rho * u;
    let mt = th(gas, gv, e, rho, u, p, out);
    (mb - mt, mb.abs() + mt.abs())
}

/// $u_b = 0$ になる管端の圧力（波の曲線 $u_i - f(p) = 0$ の根）．端のセルの状態だけで決まる（容器によらない）．
pub fn rest_pressure(gas: &Gas, c: &Prim) -> Result<f64, EndFail> {
    let ac = gas.sound(c.rho, c.p);
    if c.u + 2.0 * ac / (gas.gamma - 1.0) <= 0.0 {
        return Err(EndFail::Vacuum);
    }
    let (mut lo, mut hi) = (0.0, c.p.max(1.0));
    while wave(gas, c, hi).0 < c.u {
        hi *= 2.0;
    }
    let mut p = c.p;
    for _ in 0..200 {
        if !(p > lo && p < hi) {
            p = 0.5 * (lo + hi);
        }
        let fv = wave(gas, c, p).0 - c.u;
        if fv > 0.0 { hi = p } else { lo = p }
        if hi - lo <= 4.0 * U_ROUND * hi {
            return Ok(0.5 * (lo + hi));
        }
        let h = 1e-7 * p;
        let d = (wave(gas, c, p + h).0 - wave(gas, c, p - h).0) / (2.0 * h);
        p -= fv / d;
    }
    Ok(0.5 * (lo + hi))
}

/// 比熱が一定の気体で管端を解く（端のセルと容器が同じ気体．面のエネルギーは $c_p T$ の形）．
pub fn solve_ideal(gas: &Gas, c: &Prim, e: &EndConfig, prev_pb: f64) -> Result<EndState, EndFail> {
    solve(gas, gas, c, e, prev_pb, |rho, p| gas.gamma / (gas.gamma - 1.0) * p / rho, gas.cp() * e.t0)
}

/// 管端を解く．`c` は端のセル（流速は端へ向かう向きが正），`e` は容器．`gas` は端のセルの凍結した比熱比と気体定数，`gv` は容器の値（Q-05）．
/// `h_out(ρ, p)` は流出の管端の比 enthalpy（生成 enthalpy を含む），`h_in` は容器の比全 enthalpy（E-E08）．
pub fn solve(gas: &Gas, gv: &Gas, c: &Prim, e: &EndConfig, prev_pb: f64, h_out: impl Fn(f64, f64) -> f64, h_in: f64) -> Result<EndState, EndFail> {
    solve_with(gas, gv, c, e, prev_pb, h_out, h_in, None)
}

/// `solve` と同じ．`ps` に同じ端のセルの状態で求めた `rest_pressure` の値を渡すと，求め直さない（合流部が同じ段で何度も解くとき）．
#[allow(clippy::too_many_arguments)]
pub fn solve_with(gas: &Gas, gv: &Gas, c: &Prim, e: &EndConfig, prev_pb: f64, h_out: impl Fn(f64, f64) -> f64, h_in: f64, ps: Option<f64>) -> Result<EndState, EndFail> {
    solve_gen(gas, gv, c, e, prev_pb, h_out, h_in, ps, &throat)
}

/// 管端の流出の枝のよどみの状態 $(p_0, T_0)$（端のセルの凍結した比熱比と気体定数．Q-05．`throat` の流出の枝と同じ式）．
pub fn stagnation(gas: &Gas, rho_b: f64, u_b: f64, p_b: f64) -> (f64, f64) {
    let g = gas.gamma;
    let ab2 = g * p_b / rho_b;
    let h0 = ab2 / (g - 1.0) + 0.5 * u_b * u_b;
    let ts = h0 / gas.cp();
    (p_b * (ts * gas.r * rho_b / p_b).powf(g / (g - 1.0)), ts)
}

/// `solve_with` と同じ．絞りを通る質量の流束（端へ向かう向きが正）を `th(gas, gv, e, ρ_b, u_b, p_b, 流出か)` に替える（S-26：タービンの直列の絞り）．
/// 超音速の流出の枝は，`e.p0` を 0 にした `th` を，絞りが通せる流束の上限とする．
#[allow(clippy::too_many_arguments)]
pub fn solve_gen<T: Fn(&Gas, &Gas, &EndConfig, f64, f64, f64, bool) -> f64>(gas: &Gas, gv: &Gas, c: &Prim, e: &EndConfig, prev_pb: f64, h_out: impl Fn(f64, f64) -> f64, h_in: f64, ps: Option<f64>, th: &T) -> Result<EndState, EndFail> {
    stub!();
    if !(c.rho.is_finite() && c.u.is_finite() && c.p.is_finite() && e.psi.is_finite() && e.p0.is_finite() && e.t0.is_finite() && h_in.is_finite()) {
        return Err(EndFail::Invalid);
    }
    // 超音速の流出（管端の前提．外部のレビュー 3 の P0-3-2）：特性曲線がすべて管から出ていき，絞りがその質量流束を通せ，
    // 容器の圧力が垂直衝撃波の後の圧力以下（衝撃波が管の中へ戻らない）なら，管端の状態は端のセルの状態そのもの
    let ac = gas.sound(c.rho, c.p);
    if e.psi > 0.0 && c.u >= ac {
        let (g, mach) = (gas.gamma, c.u / ac);
        let p2 = c.p * (1.0 + 2.0 * g / (g + 1.0) * (mach * mach - 1.0));
        let cap = th(gas, gv, &EndConfig { p0: 0.0, ..*e }, c.rho, c.u, c.p, true);
        if c.rho * c.u <= cap && e.p0 <= p2 {
            let m = c.rho * c.u;
            let mut fy = [0.0; NY];
            for k in 0..NY {
                fy[k] = m * c.y[k];
            }
            let h = h_out(c.rho, c.p) + 0.5 * c.u * c.u;
            return Ok(EndState { rho_b: c.rho, u_b: c.u, p_b: c.p, flux: Flux { m, mom: m * c.u + c.p, e: m * h, y: fy }, iters: 0, p_star: c.p, at_edge: false });
        }
    }
    let ps = match ps {
        Some(v) => v,
        None => rest_pressure(gas, c)?,
    };
    let mut at_edge = false;
    let (p_b, iters) = if e.psi <= 0.0 || ps == e.p0 {
        (ps, 0)
    } else {
        let out = ps > e.p0;
        let (mut lo, mut hi) = if out { (e.p0, ps) } else { (ps, e.p0) };
        let (glo, _) = residual(gas, gv, c, e, lo, out, th);
        let (ghi, _) = residual(gas, gv, c, e, hi, out, th);
        if glo.is_nan() || ghi.is_nan() {
            return Err(EndFail::Invalid);
        }
        if glo * ghi > 0.0 {
            // 区間の端で符号が変わらない（流出が音速を超える所）：端の値を解とする
            let pick = if glo.abs() < ghi.abs() { lo } else { hi };
            at_edge = true;
            (pick, 0)
        } else {
            let sign_lo = glo.signum();
            // 挟み込みの割線法（Illinois．S-02 の手順 4）：初めの値は前の段の解．片側の端が続けて残ったら，その端の残差を半分にする．
            // 端の残差が有限でない（流入の流速の上限を超えた −∞）間は二分法（割線の式に入れない）
            let mut p = if prev_pb > lo && prev_pb < hi { prev_pb } else { 0.5 * (lo + hi) };
            let (mut flo, mut fhi) = (glo, ghi);
            let mut side = 0i32;
            let mut it = 0;
            loop {
                it += 1;
                let (gr, scale) = residual(gas, gv, c, e, p, out, th);
                // 止める条件：残差が流束の大きさの 1e-12 以下か，挟んだ区間が圧力の 1e-13 以下（残差の評価に冪と差があり，丸めの上界の何倍もの雑音が乗るため）．
                // 残差が無限（流速の上限を超える試しの値）なら止めない
                if gr.is_nan() {
                    return Err(EndFail::Invalid);
                }
                if (gr.is_finite() && gr.abs() <= 1e-12 * scale) || hi - lo <= 1e-13 * hi {
                    break (p, it);
                }
                if it >= MAX_ITER {
                    return Err(EndFail::NotConverged);
                }
                if gr.signum() == sign_lo {
                    lo = p;
                    flo = gr;
                    if side == 1 {
                        fhi *= 0.5;
                    }
                    side = 1;
                } else {
                    hi = p;
                    fhi = gr;
                    if side == -1 {
                        flo *= 0.5;
                    }
                    side = -1;
                }
                p = if flo.is_finite() && fhi.is_finite() && fhi != flo {
                    let x = (lo * fhi - hi * flo) / (fhi - flo);
                    if x > lo && x < hi { x } else { 0.5 * (lo + hi) }
                } else {
                    0.5 * (lo + hi)
                };
                if hi - lo <= 1e-13 * hi {
                    // 区間が閉じた：端のうち残差の小さい方を次に評価して止める
                    p = if flo.abs() < fhi.abs() { lo } else { hi };
                }
            }
        }
    };
    let (u_b, rho_b) = if e.psi <= 0.0 || p_b == ps { (0.0, wave(gas, c, p_b).1) } else { boundary(gas, gv, c, e, p_b, ps > e.p0) };
    if !(rho_b > 0.0 && rho_b.is_finite()) {
        return Err(EndFail::Vacuum);
    }
    // E-E08：面の流束．エネルギーは比全 enthalpy（流出は管端の状態，流入は容器の値 $H_J = c_p T_0$）
    let m = rho_b * u_b;
    let (h, y) = if u_b > 0.0 { (h_out(rho_b, p_b) + 0.5 * u_b * u_b, c.y) } else { (h_in, e.y0) };
    let mut fy = [0.0; NY];
    for k in 0..NY {
        fy[k] = m * y[k];
    }
    Ok(EndState { rho_b, u_b, p_b, flux: Flux { m, mom: m * u_b + p_b, e: m * h, y: fy }, iters, p_star: ps, at_edge })
}

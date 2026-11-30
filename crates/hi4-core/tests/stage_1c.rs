//! 段階 1c の物理テスト（S-04：管の中の CO と NO の反応速度）．
//! 関数の名前は確かめることの番号（K-nn）で始める．判定は `docs/model/README.md` の A，B，C．

mod common;
use common::*;
use hi4_core::chem::{self, Rates};
use hi4_core::thermo::{self, RealGas, Warm, NS};
use hi4_core::{Pipe, PipeConfig, NY};

const P_ATM: f64 = 101_325.0;

fn rg() -> RealGas {
    RealGas::default()
}

/// 当量比 $\phi$ の既燃ガス（基底の成分．CO と NO は与えた質量分率）．
fn burned(g: &RealGas, phi: f64, yco: f64, yno: f64) -> [f64; NY] {
    let af = g.af_st() / phi;
    [0.0, 0.0, af / (1.0 + af), 1.0 / (1.0 + af), yco, yno]
}

/// 密度を，圧力と温度から求める（$p = \rho R(T, \rho) T$ を不動点で解く）．
fn rho_pt(g: &RealGas, p: f64, t: f64, y: &[f64; NY]) -> f64 {
    let mut w = Warm::default();
    let mut rho = p / (g.r_air() * t);
    for _ in 0..50 {
        rho = p / (g.props(t, rho, y, &mut w).unwrap().r * t);
    }
    rho
}

/// 温度と密度を一定にして（平衡の濃度と係数が一定），反応の段を `steps` 回進める．各段の後の (CO, NO) の濃度 [mol/m³] を返す．
fn run_fixed(g: &RealGas, t: f64, rho: f64, y0: [f64; NY], dt: f64, steps: usize) -> (Vec<(f64, f64)>, Rates) {
    let mut y = y0;
    let mut w = Warm::default();
    let mut out = Vec::with_capacity(steps);
    let mut r = g.rates(t, rho, &y, &mut w).unwrap();
    for _ in 0..steps {
        r = chem::react(g, t, rho, &mut y, dt, &mut w).unwrap();
        out.push((rho * y[4] / thermo::molar_mass(thermo::CO), rho * y[5] / thermo::molar_mass(thermo::NO)));
    }
    (out, r)
}

/// CO の濃度を，平衡の値の `gamma0` 倍にした組成（NO は平衡の値）．
fn with_co(g: &RealGas, t: f64, rho: f64, y: [f64; NY], gamma0: f64, alpha0: f64) -> ([f64; NY], Rates) {
    let r = g.rates(t, rho, &y, &mut Warm::default()).unwrap();
    let mut y = y;
    y[4] = gamma0 * r.co_e * thermo::molar_mass(thermo::CO) / rho;
    y[5] = alpha0 * r.no_e * thermo::molar_mass(thermo::NO) / rho;
    (y, r)
}

/// K-72：温度と圧力（ここでは密度）を一定にした CO の時間変化が $\gamma(t) = 1 + (\gamma_0 - 1)e^{-t/\tau}$，$\tau = 1/\lambda_{\mathrm{CO}}$ に一致する（判定 A．S-04）．
#[test]
fn k72_e_r03_co_relaxation() {
    let g = rg();
    for phi in [0.9, 1.0, 1.1] {
        for t in [1600.0, 2000.0, 2400.0] {
            let y = burned(&g, phi, 0.0, 0.0);
            let rho = rho_pt(&g, P_ATM, t, &y);
            for gamma0 in [0.0, 0.5, 3.0] {
                let (y0, r0) = with_co(&g, t, rho, y, gamma0, 1.0);
                let tau = 1.0 / r0.lam_co;
                let steps = 50;
                let dt = 0.1 * tau;
                let (out, r) = run_fixed(&g, t, rho, y0, dt, steps);
                let k = steps as f64;
                let exact = r.co_e * (1.0 + (gamma0 - 1.0) * (-(k * dt) / tau).exp());
                // 演算の数：段ごとに平衡を解き直す（その丸めが係数に乗る）ので，段の数 × 平衡の演算（約 400）
                judge_a(&format!("K-72（当量比 {phi}，{t} K，γ0 {gamma0}）"), out[steps - 1].0 - exact, k * 400.0, r.co_e * (1.0 + gamma0));
            }
        }
    }
}

/// 刻みを変えて進めた値の列が，有限で，平衡の値へ単調に近づき（振動しない），十分な時間の後に平衡の値に収束するか．
fn monotone_to(name: &str, v: &[f64], eq: f64) {
    let mut prev_gap = (v[0] - eq).abs() * 2.0 + f64::MIN_POSITIVE;
    let side = (v[0] - eq).signum();
    for (k, &x) in v.iter().enumerate() {
        assert!(x.is_finite() && x >= 0.0, "{name}：{k} 段で有限でないか負 {x}");
        let gap = x - eq;
        assert!(gap == 0.0 || gap.signum() == side || gap.abs() <= 1e-12 * eq.abs(), "{name}：{k} 段で平衡の値をまたいだ（振動）{x} {eq}");
        assert!(gap.abs() <= prev_gap * (1.0 + 1e-12), "{name}：{k} 段で平衡から離れた");
        prev_gap = gap.abs();
    }
    let last = *v.last().unwrap();
    assert!((last - eq).abs() <= 1e-9 * eq.abs().max(1e-30), "{name}：十分な時間の後 {last:e} が平衡の値 {eq:e} に収束しない");
}

/// K-73：CO の刻みを 10 倍ずつ変えても，値が有限で，振動せず，同じ値（平衡）に収束する．
#[test]
fn k73_e_r03_co_stability() {
    let g = rg();
    let y = burned(&g, 1.0, 0.0, 0.0);
    for t in [1200.0, 2000.0, 2800.0] {
        let rho = rho_pt(&g, P_ATM, t, &y);
        for gamma0 in [0.0, 5.0] {
            let (y0, r0) = with_co(&g, t, rho, y, gamma0, 1.0);
            let tau = 1.0 / r0.lam_co;
            for f in [0.1_f64, 1.0, 10.0, 100.0] {
                let steps = (60.0 / f).ceil().max(20.0) as usize;
                let (out, r) = run_fixed(&g, t, rho, y0, f * tau, steps);
                let v: Vec<f64> = out.iter().map(|x| x.0).collect();
                monotone_to(&format!("K-73（{t} K，γ0 {gamma0}，刻み {f} τ）"), &v, r.co_e);
            }
        }
    }
}

/// D-23 の積分の表式：$\left[-\tfrac{1+K}{2}\ln\lvert 1-\alpha\rvert + \tfrac{1-K}{2}\ln(1+\alpha)\right]_{\alpha_0}^{\alpha} = 2R_1 t/[\mathrm{NO}]_e$ を $\alpha$ について解く（1 変数の Newton 法．$\alpha$ は単調）．
fn alpha_exact(r: &Rates, alpha0: f64, t: f64) -> f64 {
    let k = r.r1 / (r.no_e * r.s);
    let f = |a: f64| -0.5 * (1.0 + k) * (1.0 - a).abs().ln() + 0.5 * (1.0 - k) * (1.0 + a).ln();
    let target = f(alpha0) + 2.0 * r.r1 * t / r.no_e;
    let mut a = alpha0;
    // α0 < 1 から始めると 1 へ下から近づく
    let (mut lo, mut hi) = (alpha0, 1.0);
    for _ in 0..200 {
        let fv = f(a) - target;
        let df = 0.5 * (1.0 + k) / (1.0 - a) + 0.5 * (1.0 - k) / (1.0 + a);
        if fv > 0.0 { hi = a } else { lo = a }
        let an = a - fv / df;
        let next = if an > lo && an < hi { an } else { 0.5 * (lo + hi) };
        if (next - a).abs() <= 1e-15 {
            return next;
        }
        a = next;
    }
    a
}

/// K-85：温度と圧力（ここでは密度）を一定にした NO の時間変化が，D-23 の積分の表式に後退 Euler の 1 次で収束する（判定 B）．十分な時間の後，平衡の値に収束する．
#[test]
fn k85_e_r04_no_relaxation() {
    let g = rg();
    for phi in [0.9, 1.0] {
        for t in [2400.0, 2800.0] {
            let y = burned(&g, phi, 0.0, 0.0);
            let rho = rho_pt(&g, P_ATM, t, &y);
            for alpha0 in [0.0, 0.3, 0.6, 0.9] {
                let (y0, r0) = with_co(&g, t, rho, y, 1.0, alpha0);
                let tau = r0.no_e / (4.0 * r0.r1);
                let t_end = tau;
                let e: [f64; 3] = std::array::from_fn(|m| {
                    let steps = 20 << m;
                    let (out, r) = run_fixed(&g, t, rho, y0, t_end / steps as f64, steps);
                    (out[steps - 1].1 / r.no_e - alpha_exact(&r, alpha0, t_end)).abs()
                });
                judge_b(&format!("K-85（当量比 {phi}，{t} K，α0 {alpha0}）"), e, 1.0, 1e-12);
                let (out, r) = run_fixed(&g, t, rho, y0, tau, 100);
                let a = out[99].1 / r.no_e;
                assert!((a - 1.0).abs() <= 1e-9, "K-85：十分な時間の後の α {a}");
            }
        }
    }
}

/// K-86：NO の刻みを 10 倍ずつ変えても，値が有限で，振動せず，同じ値（平衡）に収束する．$\alpha > 1$ から始めると上から単調に近づく．
#[test]
fn k86_e_r04_no_stability() {
    let g = rg();
    let y = burned(&g, 1.0, 0.0, 0.0);
    for t in [2000.0, 2400.0, 2800.0] {
        let rho = rho_pt(&g, P_ATM, t, &y);
        for alpha0 in [0.0, 0.5, 3.0] {
            let (y0, r0) = with_co(&g, t, rho, y, 1.0, alpha0);
            let tau = r0.no_e / (4.0 * r0.r1);
            for f in [0.1_f64, 1.0, 10.0, 100.0] {
                let steps = (80.0 / f).ceil().max(20.0) as usize; // 後退 Euler は大きな刻みで 1 段あたり 1/(1 + Δt/τ) ずつ近づくので，段は 20 以上
                let (out, r) = run_fixed(&g, t, rho, y0, f * tau, steps);
                let v: Vec<f64> = out.iter().map(|x| x.1).collect();
                monotone_to(&format!("K-86（{t} K，α0 {alpha0}，刻み {f} τ）"), &v, r.no_e);
            }
        }
    }
}

/// K-48 の気体：当量比 1.1 の既燃ガス（CO と NO は 2400 K，101.325 kPa の拘束しない平衡の値）と空気を，全体の当量比 0.9 に混ぜる．
fn k48_mixture(g: &RealGas) -> [f64; NY] {
    let yb = burned(g, 1.1, 0.0, 0.0);
    let rho = rho_pt(g, P_ATM, 2400.0, &yb);
    let n = g.equilibrium(2400.0, rho, &yb, &mut Warm::default()).unwrap();
    let (yco, yno) = (n[thermo::CO] * thermo::molar_mass(thermo::CO), n[thermo::NO] * thermo::molar_mass(thermo::NO));
    // 既燃ガスの質量の割合 x：燃料由来 x f，空気 x (1 − f) + (1 − x)．当量比 = af_st × 燃料 / 空気 = 0.9
    let f = yb[3];
    let x = 0.9 / (g.af_st() * f + 0.9 * f);
    [1.0 - x, 0.0, x * yb[2], x * yb[3], x * yco, x * yno]
}

/// K-48：両端を閉じた断熱の管で，反応があっても全内部エネルギーが変わらず（判定 A），温度が，その時刻の組成と初めの内部エネルギーから逆算した値と合う（判定 A）．
#[test]
fn k48_e_p04_e_h01_closed_reacting_pipe() {
    let g = rg();
    let y = k48_mixture(&g);
    let rho = rho_pt(&g, P_ATM, 1100.0, &y);
    let mut cfg = PipeConfig::uniform(air(), 10, 1.0, 0.04);
    cfg.real = Some(g.clone());
    cfg.reactions = true;
    let mut p = pipe_with(cfg, move |_| (rho, 0.0, P_ATM, y));
    let e0 = p.totals()[2];
    let e_spec0 = e0 / p.totals()[0];
    let r0 = g.rates(1100.0, rho, &y, &mut Warm::default()).unwrap();
    let tau_co = 1.0 / r0.lam_co;
    let t_end = (3.0 * tau_co).min(2.0);
    println!("K-48：初めの CO {:.4e}，NO {:.4e}（質量分率），平衡の CO {:.4e}，NO {:.4e}，τ_CO {tau_co:.3e} s，計算の時間 {t_end:.3e} s", y[4], y[5], r0.co_e * thermo::molar_mass(thermo::CO) / rho, r0.no_e * thermo::molar_mass(thermo::NO) / rho);
    let mut steps = 0.0;
    let mut next = 0.0;
    let mut out = vec![hi4_core::Prim::default(); 10];
    while p.time() < t_end {
        p.step_once(f64::INFINITY).unwrap();
        steps += 1.0;
        if p.time() >= next {
            p.snapshot(&mut out).unwrap();
            println!("  t {:.3e} s：T {:.3} K，CO {:.4e}，NO {:.4e}", p.time(), p.temperature(5), out[5].y[4], out[5].y[5]);
            next += t_end / 8.0;
        }
    }
    p.snapshot(&mut out).unwrap();
    let n_ops = steps * 3.0 * (p.n() as f64 + 8.0);
    let e1 = p.totals()[2];
    judge_a("K-48 全内部エネルギー", e1 - e0, n_ops, e0.abs() * 20.0);
    for (i, w) in out.iter().enumerate() {
        let mut wm = Warm::default();
        let (t_ref, pr) = g.temperature(w.rho, e_spec0, &w.y, 1100.0, &mut wm).unwrap();
        judge_a(&format!("K-48 温度（セル {i}）"), p.temperature(i) - t_ref, n_ops, 20.0 * pr.e_abs / pr.cv);
    }
    println!("K-48：温度の上がり {:.3} K，CO の変化 {:.4e} kg，NO の変化 {:.4e} kg", p.temperature(5) - 1100.0, p.produced()[0], p.produced()[1]);
}

/// 保存：S-03 の衝撃波管（2 つの気体）に反応を入れて，質量，全エネルギー，元素の量が変わらず，CO と NO の量の変化が反応で生じた量と合う（判定 A）．
#[test]
fn conservation_reacting() {
    let g = rg();
    let yb = burned(&g, 1.0, 0.0, 0.0);
    let (rl, rr) = (rho_pt(&g, 500e3, 2400.0, &yb), rho_pt(&g, 100e3, 400.0, &hi4_core::Y_AIR));
    let mut cfg = PipeConfig::uniform(air(), 200, 1.0, 0.04);
    cfg.real = Some(g.clone());
    cfg.reactions = true;
    let mut p = pipe_with(cfg, move |x| if x < 0.5 { (rl, 0.0, 500e3, yb) } else { (rr, 0.0, 100e3, hi4_core::Y_AIR) });
    let a = p.totals();
    let mut steps = 0.0;
    while p.time() < 3e-4 {
        p.step_once(f64::INFINITY).unwrap();
        steps += 1.0;
    }
    let b = p.totals();
    let elem = |t: &[f64; 9]| {
        let y: [f64; NY] = std::array::from_fn(|k| t[3 + k]);
        g.elements(&y).0
    };
    let (ea, eb) = (elem(&a), elem(&b));
    let n_ops = steps * 3.0 * (p.n() as f64 + 8.0);
    judge_a("保存（質量）", b[0] - a[0], n_ops, a[0]);
    judge_a("保存（全エネルギー）", b[2] - a[2], n_ops, a[2].abs().max(b[2].abs()) * 20.0);
    for i in 0..4 {
        judge_a(&format!("保存（元素 {i}）"), eb[i] - ea[i], n_ops, ea[i].abs().max(1e-300));
    }
    let pr = p.produced();
    println!("反応で生じた CO {:.4e} kg，NO {:.4e} kg", pr[0], pr[1]);
    assert!(pr[0] > 0.0 && pr[1] > 0.0, "2400 K の既燃ガスで CO と NO が生じない");
    judge_a("保存（CO の収支）", b[7] - a[7] - pr[0], n_ops, b[7].abs() + pr[0].abs());
    judge_a("保存（NO の収支）", b[8] - a[8] - pr[1], n_ops, b[8].abs() + pr[1].abs());
}

/// 測ること（S-04 の 2）：緩和の時間 $\tau_{\mathrm{CO}}$，$\tau_{\mathrm{NO}}$（モデルが予測する量．判定しない）．
#[test]
#[ignore]
fn measure_relaxation_times() {
    let g = rg();
    println!("T [K] | 当量比 | τ_CO [s] | τ_NO [s] | 平衡の CO [質量分率] | 平衡の NO [質量分率]");
    for phi in [0.8, 0.9, 1.0, 1.1, 1.2] {
        for t in [900.0, 1000.0, 1200.0, 1400.0, 1600.0, 2000.0, 2400.0, 2800.0] {
            let y = burned(&g, phi, 0.0, 0.0);
            let rho = rho_pt(&g, P_ATM, t, &y);
            let r = g.rates(t, rho, &y, &mut Warm::default()).unwrap();
            let n: [f64; NS] = g.equilibrium(t, rho, &y, &mut Warm::default()).unwrap();
            println!(
                "{t} | {phi} | {:.3e} | {:.3e} | {:.3e} | {:.3e}",
                1.0 / r.lam_co,
                r.no_e / (4.0 * r.r1),
                n[thermo::CO] * thermo::molar_mass(thermo::CO),
                n[thermo::NO] * thermo::molar_mass(thermo::NO)
            );
        }
    }
}

/// 管の中のセルの例（使わない警告を避ける）．
#[allow(dead_code)]
fn _pipe(p: &Pipe) -> usize {
    p.n()
}


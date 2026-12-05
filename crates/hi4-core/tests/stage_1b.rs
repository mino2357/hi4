//! 段階 1b の物理テスト（S-03：6 成分の熱物性と，CO と NO を拘束した平衡）．
//! 関数の名前は確かめることの番号（K-nn）で始める．判定は `docs/model/README.md` の A，B，C．

mod common;
use common::*;
use hi4_core::thermo::{self, RealGas, Warm, NS};
use hi4_core::{EndConfig, Pipe, PipeConfig, Prim, NY};

const P_ATM: f64 = 101_325.0;

fn rg() -> RealGas {
    RealGas::default()
}

/// 当量比 $\phi$ の既燃ガス（基底の成分．CO と NO は与えた質量分率）．
fn burned(g: &RealGas, phi: f64, yco: f64, yno: f64) -> [f64; NY] {
    let af = g.af_st() / phi;
    [0.0, 0.0, af / (1.0 + af), 1.0 / (1.0 + af), yco, yno]
}

/// 6 成分の管（一様．両端は閉端）．
fn real_pipe(n: usize, len: f64, f: impl Fn(f64) -> (f64, f64, f64, [f64; NY])) -> Pipe {
    let mut cfg = PipeConfig::uniform(air(), n, len, 0.04);
    cfg.real = Some(rg());
    pipe_with(cfg, f)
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

/// K-41：空気，燃料の蒸気の気体定数と量論空燃比（`ice_2026` の REQ-29 の値．書いた桁まで同じ）．
#[test]
fn k41_e_h02_constants() {
    let g = rg();
    let r2 = |x: f64, d: i32| (x * 10f64.powi(d)).round() / 10f64.powi(d);
    println!("K-41：R_a {:.4}，R_f {:.4}，AF_st {:.4}", g.r_air(), g.r_fuel(), g.af_st());
    assert_eq!(r2(g.r_air(), 2), 288.19);
    assert_eq!(r2(g.r_fuel(), 3), 75.586);
    assert_eq!(r2(g.af_st(), 3), 14.503);
}

/// 組成の例：空気，燃料の蒸気を含む新気，当量比 0.5〜1.5 の既燃ガス（CO と NO を含む），混ざったもの．
fn compositions(g: &RealGas) -> Vec<[f64; NY]> {
    let mut v = vec![hi4_core::Y_AIR, [0.93, 0.07, 0.0, 0.0, 0.0, 0.0]];
    for phi in [0.5, 0.8, 1.0, 1.2, 1.5] {
        v.push(burned(g, phi, 0.0, 0.0));
        v.push(burned(g, phi, 0.01, 0.002));
    }
    let b = burned(g, 1.2, 0.02, 0.001);
    v.push(std::array::from_fn(|k| if k < 4 { 0.4 * hi4_core::Y_AIR[k] + 0.6 * b[k] } else { 0.6 * b[k] }));
    v
}

/// K-42：200〜3000 K の温度と組成から内部エネルギーを求め，逆算した温度で内部エネルギーが合う（判定 A）．
#[test]
fn k42_e_h01_inverse() {
    let g = rg();
    let mut worst = 0.0_f64;
    for y in compositions(&g) {
        for rho in [0.3, 1.0, 5.0] {
            let mut t = 200.0;
            while t <= 3000.0 {
                let mut w = Warm::default();
                let pr = g.props(t, rho, &y, &mut w).unwrap();
                let (t2, pr2) = g.temperature(rho, pr.e, &y, 1000.0, &mut w).unwrap();
                let r = pr2.e - pr.e;
                let bound = C_A * gamma_n(64.0) * pr.e_abs.max(pr2.e_abs);
                worst = worst.max(r.abs() / bound);
                assert!(r.abs() <= bound, "K-42：T {t}，ρ {rho}，y {y:?}：e の残差 {r:e}（上界 {bound:e}），T' {t2}");
                t += 37.0;
            }
        }
    }
    println!("K-42：残差 ÷ 上界 の最大 {worst:.3}");
}

/// K-74：拘束した平衡が，元素の保存と H2 + ½O2 ⇌ H2O の平衡の関係を満たす．CO と NO を平衡の値にすると，拘束しない平衡に一致する（判定 A）．
#[test]
fn k74_e_r02_constrained_equilibrium() {
    let g = rg();
    for (t, rho, phi) in [(1500.0, 0.5, 1.0), (2400.0, 2.0, 1.0), (2800.0, 4.0, 1.2), (2200.0, 1.0, 0.8)] {
        let y = burned(&g, phi, 0.0, 0.0);
        let (b, _, _, _) = g.elements(&y);
        // 拘束しない平衡（10 種）
        let mut w = Warm::default();
        let full = g.gibbs(t, rho, &b, &[-1.0; NS], &mut w).unwrap();
        // CO と NO をその値に拘束した平衡
        let mut fixed = [-1.0; NS];
        fixed[thermo::CO] = full[thermo::CO];
        fixed[thermo::NO] = full[thermo::NO];
        let mut w2 = Warm::default();
        let n = g.gibbs(t, rho, &b, &fixed, &mut w2).unwrap();
        for j in 0..NS {
            // 演算の数は，反復（最大 100 回）× 1 回の演算（約 40）．未定乗数の方程式は，モル数が 1e-12〜50 にわたり条件が悪い
            judge_a(&format!("K-74 一致（T {t}，種 {j}）"), n[j] - full[j], 4000.0, full[j].abs().max(1e-30));
        }
        // 元素の保存
        for (i, &bi) in b.iter().enumerate() {
            let s: f64 = (0..NS).map(|j| thermo::ATOMS[j][i] * n[j]).sum();
            let sa: f64 = (0..NS).map(|j| (thermo::ATOMS[j][i] * n[j]).abs()).sum();
            judge_a(&format!("K-74 元素 {i}（T {t}）"), s - bi, 40.0, sa);
        }
        // H2 + ½O2 ⇌ H2O：ln(p_H2O) − ln(p_H2) − ½ ln(p_O2) = −(g_H2O − g_H2 − ½ g_O2)（分圧は標準圧で割る）
        let c = rho * thermo::RU * t / thermo::P_STD;
        let lp = |j: usize| (n[j] * c).ln();
        let lhs = lp(thermo::H2O) - lp(thermo::H2) - 0.5 * lp(thermo::O2);
        let rhs = -(thermo::gibbs_rt(thermo::H2O, t) - thermo::gibbs_rt(thermo::H2, t) - 0.5 * thermo::gibbs_rt(thermo::O2, t));
        judge_a(&format!("K-74 H2O の平衡（T {t}）"), lhs - rhs, 400.0, lhs.abs() + rhs.abs() + 50.0);
    }
}

/// K-140：切り替えの区間の前後で内部エネルギーが連続（差分の傾きが有限で正）で，区間をまたぐ温度の逆算が収束する（判定 A）．
#[test]
fn k140_e_h01_e_r02_switch_continuity() {
    let g = rg();
    for y in compositions(&g) {
        for rho in [0.3, 3.0] {
            for tc in [g.t_lo, g.t_hi] {
                let mut w = Warm::default();
                let d = 1e-4;
                let e1 = g.props(tc - d, rho, &y, &mut w).unwrap();
                let e2 = g.props(tc + d, rho, &y, &mut w).unwrap();
                let slope = (e2.e - e1.e) / (2.0 * d);
                assert!(slope > 0.5 * e1.cv && slope < 5.0 * e1.cv, "K-140：T {tc} で傾き {slope}，c_v {}", e1.cv);
            }
            let mut t = g.t_lo - 60.0;
            while t <= g.t_hi + 60.0 {
                let mut w = Warm::default();
                let pr = g.props(t, rho, &y, &mut w).unwrap();
                let (_, pr2) = g.temperature(rho, pr.e, &y, 300.0, &mut w).expect("K-140：逆算が収束しない");
                judge_a("K-140 逆算", pr2.e - pr.e, 64.0, pr.e_abs.max(pr2.e_abs));
                t += 1.7;
            }
        }
    }
}

/// 2 つの気体の衝撃波管（左：既燃ガス 1800 K，右：空気 400 K）．
fn tube(n: usize) -> Pipe {
    let g = rg();
    let yb = burned(&g, 1.0, 0.0, 0.0);
    let (rl, rr) = (rho_pt(&g, 500e3, 1800.0, &yb), rho_pt(&g, 100e3, 400.0, &hi4_core::Y_AIR));
    real_pipe(n, 1.0, move |x| if x < 0.5 { (rl, 0.0, 500e3, yb) } else { (rr, 0.0, 100e3, hi4_core::Y_AIR) })
}

/// 保存：2 つの気体の閉じた管で，質量，全エネルギー，元素（C，H，O，N）が変わらない（判定 A）．
#[test]
fn conservation_real_gas() {
    let g = rg();
    let mut p = tube(200);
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
    println!("熱物性の呼び出し：{:?}", p.thermo_stats());
}

/// K-45，K-46（2 つの気体）：新気（350 K）と既燃ガス（1000 K，当量比 1）の境目を運んだときの，圧力と流速の乱れ（判定 C：ε_contact．初めの境目は 6 セルの幅）と，境目の幅（段差から始め，境目が 50 セル進む格子で 6 セル以下）．
#[test]
fn k45_k46_e_p11_contact_two_gases() {
    // K-45：初めの境目を 6 セルの幅にする（段差の 1 セルで 2 つの気体が混ざるときの波を除く．Q-10 の決定）
    let (dp, du, _) = contact_two_gases(false, 6);
    assert!(dp <= EPS_CONTACT && du <= EPS_CONTACT, "K-45：乱れ 圧力 {dp:e}，流速 {du:e}");
    // K-46 と，段差から始めた乱れ（測って記録する）
    let (_, _, w) = contact_two_gases(false, 0);
    assert!(w <= 6, "K-46：境目の幅 {w} セル");
}

/// Q-10 の比べ：double-flux で同じ計算をしたときの乱れと，エネルギーの保存の崩れ（測るだけ）．
#[test]
#[ignore]
fn measure_q10_double_flux() {
    contact_two_gases(true, 0);
}

/// K-45 の比べ：初めの境目を段差から 8 セルの幅までなめらかにしたときの乱れ（測るだけ）．
#[test]
#[ignore]
fn measure_k45_smoothed() {
    for w in [0, 2, 4, 6, 8] {
        contact_two_gases(false, w);
    }
}

/// 2 つの気体の境目を運び，境目のまわりの圧力と流速の乱れ（相対）と，境目の幅（セルの数）を返す．
fn contact_two_gases(df: bool, smooth: usize) -> (f64, f64, usize) {
    let g = rg();
    let n = 100;
    let (u0, p0) = (50.0, P_ATM);
    let yb = burned(&g, 1.0, 0.0, 0.0);
    let ya = hi4_core::Y_AIR;
    let (ra, rb) = (rho_pt(&g, p0, 350.0, &ya), rho_pt(&g, p0, 1000.0, &yb));
    // 入口の容器：比全 enthalpy が新気の h + u²/2 になる温度（よどみ圧は凍結した比熱比の等エントロピー）
    let mut w = Warm::default();
    let pa = g.props(350.0, ra, &ya, &mut w).unwrap();
    let h_target = pa.e + pa.r * 350.0 + 0.5 * u0 * u0;
    let (mut lo, mut hi) = (350.0, 400.0);
    for _ in 0..100 {
        let t = 0.5 * (lo + hi);
        let pr = g.props(t, rho_pt(&g, p0, t, &ya), &ya, &mut w).unwrap();
        if pr.e + pr.r * t < h_target { lo = t } else { hi = t }
    }
    let t0 = 0.5 * (lo + hi);
    let gam = (pa.cv + pa.r) / pa.cv;
    let mut cfg = PipeConfig::uniform(air(), n, 1.0, 0.04);
    cfg.real = Some(g.clone());
    cfg.left = EndConfig { psi: 1.0, p0: p0 * (t0 / 350.0).powf(gam / (gam - 1.0)), t0, y0: ya };
    cfg.right = EndConfig { psi: 1.0, p0, t0: 1000.0, y0: yb };
    cfg.double_flux = df;
    // 初めの境目：smooth = 0 は段差．ほかは smooth セルの幅で温度と組成を 1 次に変える
    let gg = g.clone();
    let dx = 1.0 / n as f64;
    let mut p = pipe_with(cfg, move |x| {
        let s = if smooth == 0 { if x < 0.25 { 0.0 } else { 1.0 } } else { ((x - 0.25) / (smooth as f64 * dx) + 0.5).clamp(0.0, 1.0) };
        if s == 0.0 {
            return (ra, u0, p0, ya);
        }
        if s == 1.0 {
            return (rb, u0, p0, yb);
        }
        let y: [f64; NY] = std::array::from_fn(|k| (1.0 - s) * ya[k] + s * yb[k]);
        let t = 350.0 + s * 650.0;
        (rho_pt(&gg, p0, t, &y), u0, p0, y)
    });
    let e_start = p.totals()[2];
    p.step(0.5 / u0).unwrap();
    // 乱れは，管端の影響を除くため，境目のまわり（中央の 60 セル）で測る
    let (mut dp, mut du) = (0.0_f64, 0.0_f64);
    for i in 20..80 {
        let w = p.prim(i);
        dp = dp.max((w.p - p0).abs() / p0);
        du = du.max((w.u - u0).abs() / u0);
    }
    let yb_: Vec<f64> = (0..n).map(|i| p.prim(i).y[2] + p.prim(i).y[3]).collect();
    let i10 = yb_.iter().position(|&y| y > 0.1).unwrap();
    let i90 = yb_.iter().position(|&y| y > 0.9).unwrap();
    println!("K-45（2 つの気体．double-flux {df}，初めの境目の幅 {smooth}）乱れ：圧力 {dp:.3e}，流速 {du:.3e}（設定 {EPS_CONTACT}）．K-46 境目の幅 {} セル．double-flux のエネルギーの変化 {:.3e} J（管の全エネルギー {:.3e} J に対して {:.2e}）", i90 - i10, p.double_flux_energy(), e_start, p.double_flux_energy() / e_start.abs());
    (dp, du, i90 - i10)
}

/// 既燃ガスの中のパルスの位置の誤差（凍結した比熱比の単純波の厳密解と比べる）．
fn burned_pulse_error(n: usize) -> f64 {
    let g = rg();
    let y = burned(&g, 1.0, 0.0, 0.0);
    let t_g = 1000.0;
    let rho0 = rho_pt(&g, P_ATM, t_g, &y);
    let mut w = Warm::default();
    let pr = g.props(t_g, rho0, &y, &mut w).unwrap();
    let gam = (pr.cv + pr.r) / pr.cv;
    let sw = SimpleWave { g: gam, rho0, p0: P_ATM, eps: 1e-3, x0: 0.3, w: 0.05 };
    let t = 0.4 / sw.a0();
    let mut p = real_pipe(n, 1.0, |x| {
        let (r, u, pp) = sw.at0(x);
        (r, u, pp, y)
    });
    p.step(t).unwrap();
    let m = 20_000;
    let (mut s, mut ws) = (0.0, 0.0);
    for i in 0..m {
        let x = (i as f64 + 0.5) / m as f64;
        let d = sw.at(x, t).2 - P_ATM;
        s += d * x;
        ws += d;
    }
    let (mut sn, mut wn) = (0.0, 0.0);
    for i in 0..p.n() {
        let d = p.prim(i).p - P_ATM;
        sn += d * p.x(i);
        wn += d;
    }
    (sn / wn - s / ws).abs()
}

/// K-47（既燃ガス）：小振幅のパルスが進む速さ（重心の位置の誤差．判定 B，次数 2）．
#[test]
fn k47_e_h06_e_p11_pulse_speed_burned() {
    let e = [burned_pulse_error(100), burned_pulse_error(200), burned_pulse_error(400)];
    judge_b("K-47 パルスの位置（既燃ガス 1000 K）", e, 2.0, 1e-12);
}

/// 測ること（S-03 の 3）：混ぜる区間の誤差．混ぜた組成の内部エネルギーと，全 10 種の平衡（CO と NO も平衡）の内部エネルギーの差．
#[test]
#[ignore]
fn measure_blend_error() {
    let g = rg();
    println!("T [K] | 当量比 | 混ぜた e − 平衡の e [kJ/kg] | 代数の e − 平衡の e [kJ/kg]");
    for phi in [0.5, 0.8, 1.0, 1.2, 1.5] {
        let y = burned(&g, phi, 0.0, 0.0);
        let (b, _, _, _) = g.elements(&y);
        for t in [900.0, 1000.0, 1100.0, 1200.0, 1300.0, 1400.0, 1600.0, 2000.0] {
            let rho = rho_pt(&g, P_ATM, t, &y);
            let mut w = Warm::default();
            let full = g.gibbs(t, rho, &b, &[-1.0; NS], &mut w).unwrap();
            // 平衡の CO，NO を運んでいる値として与えたときの混ぜた組成
            let yc: [f64; NY] = std::array::from_fn(|k| match k {
                4 => full[thermo::CO] * thermo::molar_mass(thermo::CO),
                5 => full[thermo::NO] * thermo::molar_mass(thermo::NO),
                _ => y[k],
            });
            let e_mix = g.props(t, rho, &yc, &mut w).unwrap().e;
            let mut gh = g.clone();
            gh.t_lo = 1.0;
            gh.t_hi = 2.0;
            let e_eq = gh.props(t, rho, &yc, &mut w).unwrap().e;
            let mut ga = g.clone();
            ga.t_lo = 1e9;
            ga.t_hi = 2e9;
            let e_alg = ga.props(t, rho, &yc, &mut w).unwrap().e;
            println!("{t} | {phi} | {:.3} | {:.3}", (e_mix - e_eq) / 1e3, (e_alg - e_eq) / 1e3);
        }
    }
    // 切り替えの区間（幅 400 K）を上へずらしたときの，900〜2400 K の最大の差と，それを温度に直した値（凍結した c_v で割る）
    println!("T_lo [K] | T_hi [K] | 最大の |混ぜた e − 平衡の e| [kJ/kg] | 温度に直して [K] | そのときの T [K]，当量比");
    for t_lo in [1000.0, 1100.0, 1200.0, 1300.0, 1400.0, 1500.0] {
        let mut gm = g.clone();
        gm.t_lo = t_lo;
        gm.t_hi = t_lo + 400.0;
        let (mut worst, mut worst_t, mut at) = (0.0_f64, 0.0_f64, (0.0, 0.0));
        for phi in [0.5, 0.8, 1.0, 1.2, 1.5] {
            let y = burned(&g, phi, 0.0, 0.0);
            let (b, _, _, _) = g.elements(&y);
            let mut t = 900.0;
            while t <= 2400.0 {
                let rho = rho_pt(&g, P_ATM, t, &y);
                let mut w = Warm::default();
                let full = g.gibbs(t, rho, &b, &[-1.0; NS], &mut w).unwrap();
                let yc: [f64; NY] = std::array::from_fn(|k| match k {
                    4 => full[thermo::CO] * thermo::molar_mass(thermo::CO),
                    5 => full[thermo::NO] * thermo::molar_mass(thermo::NO),
                    _ => y[k],
                });
                let pm = gm.props(t, rho, &yc, &mut w).unwrap();
                let mut gh = g.clone();
                gh.t_lo = 1.0;
                gh.t_hi = 2.0;
                let e_eq = gh.props(t, rho, &yc, &mut w).unwrap().e;
                let d = (pm.e - e_eq).abs();
                if d > worst {
                    worst = d;
                    worst_t = d / pm.cv;
                    at = (t, phi);
                }
                t += 10.0;
            }
        }
        println!("{t_lo} | {} | {:.4} | {:.3} | {}，{}", t_lo + 400.0, worst / 1e3, worst_t, at.0, at.1);
    }
}

/// 管の中のセルの原始変数の例（使わない警告を避ける）．
#[allow(dead_code)]
fn _prim(p: &Pipe, i: usize) -> Prim {
    p.prim(i)
}

/// 気体の凍結した比熱比，気体定数，比 enthalpy（温度と圧力から）．
fn frozen(g: &RealGas, p: f64, t: f64, y: &[f64; NY]) -> (f64, f64, f64, f64) {
    let rho = rho_pt(g, p, t, y);
    let pr = g.props(t, rho, y, &mut Warm::default()).unwrap();
    ((pr.cv + pr.r) / pr.cv, pr.r, pr.e + pr.r * t, rho)
}

/// S-03 の測ること 4（Q-05）：管端の流量を，凍結した $\gamma$（端のセルと容器のそれぞれ）と，2 つの平均とで比べる．
#[test]
#[ignore]
fn measure_q05_frozen_gamma() {
    use hi4_core::end;
    let g = rg();
    let b = burned(&g, 1.0, 0.0, 0.0);
    // （名前，流出か，セルの温度と組成，容器の温度と組成）
    let cases = [
        ("排気の流出：既燃 1150 K → 空気 300 K", true, 1150.0, b, 300.0, Y_AIR_),
        ("排気の流出：既燃 2000 K → 既燃 1150 K", true, 2000.0, b, 1150.0, b),
        ("逆流の流入：空気 300 K → 既燃 1000 K", false, 1000.0, b, 300.0, Y_AIR_),
        ("吹き出しの流入：既燃 2000 K → 既燃 1150 K", false, 1150.0, b, 2000.0, b),
    ];
    for (name, out, tc, yc, tv, yv) in cases {
        let mut worst: f64 = 0.0;
        for psi in [0.5, 1.0] {
            for r in [0.9, 0.7, 0.3] {
                let (pc, pv) = if out { (P_ATM / r, P_ATM) } else { (P_ATM, P_ATM / r) };
                let (gc, rc, _, rho_c) = frozen(&g, pc, tc, &yc);
                let (gv, rv, hv, _) = frozen(&g, pv, tv, &yv);
                let c = Prim { rho: rho_c, u: 0.0, p: pc, y: yc };
                let e = EndConfig { psi, p0: pv, t0: tv, y0: yv };
                let h_out = |rho: f64, p: f64| -> f64 {
                    let (_, pr) = g.temperature_p(rho, p, &yc, p / (rho * rc), &mut Warm::default()).unwrap();
                    pr.e + p / rho
                };
                let gas = |gamma: f64, r: f64| hi4_core::Gas { gamma, r, mu: g.mu_ref, pr: g.pr };
                let a = end::solve(&gas(gc, rc), &gas(gv, rv), &c, &e, pc, h_out, hv).unwrap();
                let ga = 0.5 * (gc + gv);
                let m = end::solve(&gas(ga, rc), &gas(ga, rv), &c, &e, pc, h_out, hv).unwrap();
                let d = (a.flux.m - m.flux.m).abs() / a.flux.m.abs();
                println!("{name}：ψ {psi}，圧力比 {r}：γ セル {gc:.4}，容器 {gv:.4}，流量 {:.5e} kg/(m²·s)，平均の γ との差 {d:.2e}", a.flux.m);
                worst = worst.max(d);
            }
        }
        println!("{name}：最大の差 {worst:.2e}");
    }
}

const Y_AIR_: [f64; NY] = hi4_core::Y_AIR;

// ───────── 試作：面の近似（熱いセルの面で平衡を解かない）の確かめ ─────────

/// 既燃ガス（温度 `t_g`）の中の圧力のパルス（振幅 1 %）を進めた後の圧力の分布（セルの値）．
fn proto_pulse(n: usize, t_g: f64, approx: bool) -> Vec<f64> {
    hi4_core::pipe::FACE_APPROX.store(approx, std::sync::atomic::Ordering::Relaxed);
    let g = rg();
    let y = burned(&g, 1.0, 0.0, 0.0);
    let rho0 = rho_pt(&g, P_ATM, t_g, &y);
    let mut w = Warm::default();
    let pr = g.props(t_g, rho0, &y, &mut w).unwrap();
    let gam = (pr.cv + pr.r) / pr.cv;
    let sw = SimpleWave { g: gam, rho0, p0: P_ATM, eps: 1e-2, x0: 0.3, w: 0.05 };
    let t = 0.4 / sw.a0();
    let mut p = real_pipe(n, 1.0, |x| {
        let (r, u, pp) = sw.at0(x);
        (r, u, pp, y)
    });
    p.step(t).unwrap();
    (0..n).map(|i| p.prim(i).p).collect()
}

/// 試作の確かめ 1：なめらかなパルスの，細かい格子（1600 セル．近似なし）に対する誤差と次数．近似の有無で比べる．
#[test]
#[ignore]
fn proto_face_pulse_order() {
    for t_g in [1000.0, 1300.0, 1500.0, 2000.0] {
        let fine = proto_pulse(1600, t_g, false);
        for approx in [false, true] {
            let mut errs = vec![];
            for n in [100usize, 200, 400] {
                let p = proto_pulse(n, t_g, approx);
                let k = 1600 / n;
                let e: f64 = (0..n).map(|i| (p[i] - fine[i * k..(i + 1) * k].iter().sum::<f64>() / k as f64).abs()).sum::<f64>() / n as f64 / P_ATM;
                errs.push(e);
            }
            println!("試作 パルス {t_g:.0} K，近似 {approx}：誤差 {:.3e} {:.3e} {:.3e}，次数 {:.2} {:.2}", errs[0], errs[1], errs[2], (errs[0] / errs[1]).log2(), (errs[1] / errs[2]).log2());
        }
    }
}

/// 新気（350 K）と既燃ガス（温度 `tb`）の境目を運んだときの圧力と流速の乱れ．
fn proto_contact(tb: f64, smooth: usize, approx: bool) -> (f64, f64) {
    hi4_core::pipe::FACE_APPROX.store(approx, std::sync::atomic::Ordering::Relaxed);
    let g = rg();
    let n = 100;
    let (u0, p0) = (50.0, P_ATM);
    let yb = burned(&g, 1.0, 0.0, 0.0);
    let ya = hi4_core::Y_AIR;
    let (ra, rb) = (rho_pt(&g, p0, 350.0, &ya), rho_pt(&g, p0, tb, &yb));
    let mut w = Warm::default();
    let pa = g.props(350.0, ra, &ya, &mut w).unwrap();
    let h_target = pa.e + pa.r * 350.0 + 0.5 * u0 * u0;
    let (mut lo, mut hi) = (350.0, 400.0);
    for _ in 0..100 {
        let t = 0.5 * (lo + hi);
        let pr = g.props(t, rho_pt(&g, p0, t, &ya), &ya, &mut w).unwrap();
        if pr.e + pr.r * t < h_target { lo = t } else { hi = t }
    }
    let t0 = 0.5 * (lo + hi);
    let gam = (pa.cv + pa.r) / pa.cv;
    let mut cfg = PipeConfig::uniform(air(), n, 1.0, 0.04);
    cfg.real = Some(g.clone());
    cfg.left = EndConfig { psi: 1.0, p0: p0 * (t0 / 350.0).powf(gam / (gam - 1.0)), t0, y0: ya };
    cfg.right = EndConfig { psi: 1.0, p0, t0: tb, y0: yb };
    let gg = g.clone();
    let dx = 1.0 / n as f64;
    let mut p = pipe_with(cfg, move |x| {
        let s = if smooth == 0 { if x < 0.25 { 0.0 } else { 1.0 } } else { ((x - 0.25) / (smooth as f64 * dx) + 0.5).clamp(0.0, 1.0) };
        if s == 0.0 {
            return (ra, u0, p0, ya);
        }
        if s == 1.0 {
            return (rb, u0, p0, yb);
        }
        let y: [f64; NY] = std::array::from_fn(|k| (1.0 - s) * ya[k] + s * yb[k]);
        let t = 350.0 + s * (tb - 350.0);
        (rho_pt(&gg, p0, t, &y), u0, p0, y)
    });
    p.step(0.5 / u0).unwrap();
    let (mut dp, mut du) = (0.0_f64, 0.0_f64);
    for i in 20..80 {
        let w = p.prim(i);
        dp = dp.max((w.p - p0).abs() / p0);
        du = du.max((w.u - u0).abs() / u0);
    }
    (dp, du)
}

/// 試作の確かめ 2：境目の圧力と流速の乱れ（K-45 と同じ量）．既燃ガスの温度と，近似の有無で比べる．
#[test]
#[ignore]
fn proto_face_contact() {
    for tb in [1000.0, 1300.0, 1500.0, 2000.0] {
        for smooth in [6usize, 0] {
            let (a, b) = (proto_contact(tb, smooth, false), proto_contact(tb, smooth, true));
            println!("試作 境目 既燃ガス {tb:.0} K，初めの幅 {smooth}：近似なし 圧力 {:.3e} 流速 {:.3e}；近似あり 圧力 {:.3e} 流速 {:.3e}（設定 {EPS_CONTACT}）", a.0, a.1, b.0, b.1);
        }
    }
}

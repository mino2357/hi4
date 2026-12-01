//! 段階 3d の物理テスト（S-11：直噴と scavenging の集計）．関数の名前は確かめることの番号（K-nn）か保存の検査で始める．

mod common;
use common::*;
use hi4_core::cylinder::injection_rate;
use hi4_core::thermo::{RealGas, Warm};
use hi4_core::{BurnedInit, CamPhase, Combustion, CycleClass, CylinderConfig, CylinderInit, CylinderWall, EndConfig, Engine, Geometry, Injection, Link, PipeConfig, Prim, System, SystemParts, Valve, NY, Y_AIR};
use std::f64::consts::PI;

const P_ATM: f64 = 101_325.0;
const EPS_CYC: f64 = 1e-3;
const CYCLE: f64 = 4.0 * PI;
/// 全開，3000 rpm で当量比がほぼ 1 になる噴射量
const M_INJ: f64 = 3.7e-5;

fn geom() -> Geometry {
    Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }
}

fn valve(open_deg: f64, lmax: f64, d: f64) -> Valve {
    valve_d(open_deg, 240.0, lmax, d)
}

fn valve_d(open_deg: f64, dur_deg: f64, lmax: f64, d: f64) -> Valve {
    Valve { theta_o: open_deg.to_radians(), duration: dur_deg.to_radians(), lmax, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) }
}

fn premixed(g: &RealGas, phi: f64) -> [f64; NY] {
    let f = phi / (g.af_st() + phi);
    [1.0 - f, f, 0.0, 0.0, 0.0, 0.0]
}

fn rho_pt(g: &RealGas, p: f64, t: f64, y: &[f64; NY]) -> f64 {
    let mut w = Warm::default();
    let mut rho = p / (g.r_air() * t);
    for _ in 0..60 {
        rho = p / (g.props(t, rho, y, &mut w).unwrap().r * t);
    }
    rho
}

fn cyl(comb: Option<Combustion>, inj: Option<Injection>, lift: f64) -> CylinderConfig {
    CylinderConfig { name: "気筒".into(), geom: geom(), offset: 0.0, intake: valve(350.0, lift, 0.033), exhaust: valve(140.0, lift, 0.028), combustion: comb, wall: comb.map(|_| CylinderWall::default()), injection: inj }
}

/// 直噴の 1 気筒と吸排気の管（各 0.3 m，20 セル）．吸気の容器は `p_in` の空気（`premix` なら当量比 1 の予混合気で噴かない），排気の容器は 1 気圧．
fn di_system(inj: Injection, p_in: f64, premix: bool) -> System {
    di_system_with(inj, p_in, premix, None)
}

/// 燃焼の設定を替えた直噴の形．
fn di_system_comb(inj: Injection, p_in: f64, comb: Combustion) -> System {
    di_system_full(inj, p_in, false, None, comb, N_TEST)
}

/// `intake` を与えれば吸気弁をそれに替える．
fn di_system_with(inj: Injection, p_in: f64, premix: bool, intake_valve: Option<Valve>) -> System {
    di_system_full(inj, p_in, premix, intake_valve, Combustion::default(), N_TEST)
}

/// 試験の管のセルの数（小さい容積の決まり K-52 が許す最も粗い大きさ．テストの時間を抑えるため）．測ることは 20．
const N_TEST: usize = 14;

fn di_system_full(inj: Injection, p_in: f64, premix: bool, intake_valve: Option<Valve>, comb: Combustion, n: usize) -> System {
    let g = RealGas::default();
    let y_in = if premix { premixed(&g, 1.0) } else { Y_AIR };
    let mk = || {
        let mut c = PipeConfig::uniform(air(), n, 0.3, 0.04);
        c.real = Some(g.clone());
        c.reactions = true;
        c
    };
    let rho_i = rho_pt(&g, p_in, 300.0, &y_in);
    let rho_e = rho_pt(&g, P_ATM, 300.0, &Y_AIR);
    let mut en = Engine::new(3000.0);
    en.theta0 = PI;
    let intake = Link::Fixed(EndConfig { psi: 1.0, p0: p_in, t0: 300.0, y0: y_in });
    let exhaust = Link::Fixed(EndConfig { psi: 1.0, p0: P_ATM, t0: 300.0, y0: Y_AIR });
    let mut c = cyl(Some(comb), (!premix).then_some(inj), 0.009);
    if let Some(v) = intake_valve {
        c.intake = v;
    }
    System::build(SystemParts {
        pipes: vec![(mk(), vec![Prim { rho: rho_i, u: 0.0, p: p_in, y: y_in }; n]), (mk(), vec![Prim { rho: rho_e, u: 0.0, p: P_ATM, y: Y_AIR }; n])],
        cylinders: vec![(c, CylinderInit { p: p_in, t: 330.0, y: y_in, burned: None })],
        links: vec![[intake, Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, exhaust]],
        engine: Some(en),
        ..Default::default()
    })
    .unwrap()
}

fn run_cycles(s: &mut System, n: usize) {
    let omega = 3000.0 * PI / 30.0;
    for _ in 0..n {
        s.step(CYCLE / omega).unwrap();
    }
}

/// 角度の差（1 サイクルで巻いたもの）．
fn wrap(d: f64) -> f64 {
    (d + 0.5 * CYCLE).rem_euclid(CYCLE) - 0.5 * CYCLE
}

/// 回転を止めた（ω = 0），弁を閉じた断熱の筒内に液体の燃料 `m0` を置き，刻み `dt` で `t_end` まで進めた系．
fn evaporating(two: bool, m0: f64, dt: f64, t_end: f64) -> System {
    let g = RealGas::default();
    let mut en = Engine::new(0.0);
    en.theta0 = 90f64.to_radians();
    let inj = Injection { m_inj: 0.0, tau_ev: 1.0e-3, ..Default::default() };
    let init = if two {
        let yb = { let f = 0.8 / (g.af_st() + 0.8); [0.0, 0.0, 1.0 - f, f, 0.0, 0.0] };
        CylinderInit { p: 2.0e6, t: 750.0, y: premixed(&g, 0.8), burned: Some(BurnedInit { fraction: 0.3, t: 2200.0, y: yb }) }
    } else {
        CylinderInit { p: 1.0e6, t: 700.0, y: Y_AIR, burned: None }
    };
    let mut s = System::build(SystemParts { cylinders: vec![(cyl(None, Some(inj), 0.0), init)], engine: Some(en), real: Some(g), ..Default::default() }).unwrap();
    s.cylinder_mut(0).set_liquid_fuel(m0);
    let n = (t_end / dt).round() as usize;
    for _ in 0..n {
        s.step_once(dt).unwrap();
    }
    s
}

/// K-80：弁を閉じ，回転を止めた断熱の筒内で，液体の燃料が気化したときの気体の温度が，エネルギーの式から求めた値に収束する（判定 B）．
/// 1 ゾーン：気化した質量 m0 (1 − e^{−t/τ}) と，U = U0 + Δm h_{f,l}，体積一定から．
/// 2 ゾーン：体積の和，圧力が同じ，全エネルギー，既燃部の比エントロピーが変わらない，の 4 式から（S-11 の手順 4 の 3 の項が誤っていれば合わない）．
#[test]
fn k80_e_i03_e_z03_evaporation_cooling() {
    let g = RealGas::default();
    let (m0, tau, t_end): (f64, f64, f64) = (3.0e-5, 1.0e-3, 3.0e-3);
    let dm = m0 * (1.0 - (-t_end / tau).exp());
    for two in [false, true] {
        // 解析の側：初めの状態（気化の前）から
        let s0 = evaporating(two, m0, 1.0, 0.0);
        let c0 = s0.cylinder(0);
        let st0 = c0.state_now();
        let (m_tot0, u0, y_tot0) = c0.totals();
        let h_fl = c0.liquid_enthalpy();
        let v = st0.v;
        let mut w = Warm::default();
        let u1 = u0 + dm * h_fl;
        let exact: (f64, f64) = if !two {
            let m = m_tot0 + dm;
            let mut y: [f64; NY] = std::array::from_fn(|k| y_tot0[k] / m);
            y[1] += dm / m;
            let (t, _) = g.temperature(m / v, u1 / m, &y, 650.0, &mut w).unwrap();
            (t, 0.0)
        } else {
            // 既燃部：質量，組成，比エントロピーは変わらない
            let mb = c0.burned_mass();
            let yb = c0.burned_composition();
            let sb0 = g.entropy(st0.t_b, mb / st0.v_b, &yb, &mut w).unwrap();
            let mu = m_tot0 - mb + dm;
            let mut yu: [f64; NY] = std::array::from_fn(|k| st0.y_u[k] * (m_tot0 - mb) / mu);
            yu[1] += dm / mu;
            let mut wb = Warm::default();
            let mut wu = Warm::default();
            // ρ_b を未知数に：既燃部の温度は比エントロピーから，未燃部は残りの体積とエネルギーから
            let mut eval = |rb: f64| -> (f64, f64, f64) {
                let mut t = st0.t_b;
                for _ in 0..100 {
                    let sv = g.entropy(t, rb, &yb, &mut wb).unwrap();
                    let q = g.props(t, rb, &yb, &mut wb).unwrap();
                    let dt = (sv - sb0) / (q.cv / t);
                    t -= dt;
                    if dt.abs() < 1e-13 * t {
                        break;
                    }
                }
                let qb = g.props(t, rb, &yb, &mut wb).unwrap();
                let ru = mu / (v - mb / rb);
                let eu = (u1 - mb * qb.e) / mu;
                let (tu, qu) = g.temperature(ru, eu, &yu, st0.t_u, &mut wu).unwrap();
                (ru * qu.r * tu - rb * qb.r * t, tu, t)
            };
            let rb0 = mb / st0.v_b;
            let (mut lo, mut hi) = (rb0 * 0.9, rb0 * 1.1);
            let (mut flo, _, _) = eval(lo);
            for _ in 0..200 {
                let mid = 0.5 * (lo + hi);
                let (f, _, _) = eval(mid);
                if f.signum() == flo.signum() {
                    lo = mid;
                    flo = f;
                } else {
                    hi = mid;
                }
                if hi - lo < 1e-15 * hi {
                    break;
                }
            }
            let (_, tu, tb) = eval(0.5 * (lo + hi));
            (tu, tb)
        };
        let errs: [f64; 3] = [t_end / 15.0, t_end / 30.0, t_end / 60.0].map(|dt| {
            let s = evaporating(two, m0, dt, t_end);
            let st = s.cylinder(0).state_now();
            let eu = (st.t_u - exact.0).abs() / exact.0;
            let eb = if two { (st.t_b - exact.1).abs() / exact.1 } else { 0.0 };
            println!("K-80 {}：刻み {:.2e} s，T_u {:.9} K（{:.9}），T_b {:.9} K（{:.9}），液体 {:.4e} kg", if two { "2 ゾーン" } else { "1 ゾーン" }, dt, st.t_u, exact.0, st.t_b, exact.1, s.cylinder(0).liquid_fuel());
            eu.max(eb)
        });
        judge_b(if two { "K-80 2 ゾーン" } else { "K-80 1 ゾーン" }, errs, 3.0, 1e-11);
    }
}

/// K-81：1 サイクルに噴いた質量と，噴射の始まりと終わりの角度が設定に一致する（判定 A）．逆に回る段で噴射率が 0．
/// 吸気が排気より高い圧力で吸気弁の逆流が無い運転では，吸気の管の燃料の蒸気の質量が 0 のまま．
#[test]
fn k81_e_i02_injection_window() {
    let inj = Injection { m_inj: M_INJ, ..Default::default() };
    for (on, omega, positive) in [(true, -300.0, false), (true, 0.0, false), (false, 300.0, false), (true, 300.0, true)] {
        let r = injection_rate(&inj, on, omega);
        assert!(r.is_finite() && r >= 0.0 && (r > 0.0) == positive, "K-81：噴射率 {r}（on {on}，ω {omega}）");
    }
    std::thread::scope(|sc| {
        let h = sc.spawn(|| {
            // 吸気 2 気圧，排気 1 気圧，吸気弁は吸気上死点から下死点まで（閉じた後の圧縮で押し戻さない）
            let mut s = di_system_with(inj, 2.0 * P_ATM, false, Some(valve_d(360.0, 180.0, 0.009, 0.033)));
            run_cycles(&mut s, 4);
            let back: f64 = s.cylinder(0).cycle_series().map(|r| r.backflow_in).sum();
            let fuel_in = s.pipe(0).totals()[4];
            println!("K-81 吸気 2 気圧：吸気弁の逆流 {back:.3e} kg，吸気の管の燃料の蒸気 {fuel_in:.3e} kg");
            assert_eq!(back, 0.0, "K-81：この運転で吸気弁の逆流がある（テストの条件を見直す）");
            assert_eq!(fuel_in, 0.0, "K-81：逆流が無いのに吸気の管に燃料がある");
        });
        let mut s = di_system(inj, P_ATM, false);
        run_cycles(&mut s, 4);
        for r in s.cylinder(0).cycle_series().skip(1) {
            println!("K-81 サイクル {}：噴いた質量 {:.12e} kg，始まり {:.12}°，終わり {:.12}°", r.cycle, r.m_inj, r.theta_inj_s.rem_euclid(CYCLE).to_degrees(), r.theta_inj_e.rem_euclid(CYCLE).to_degrees());
            let scale = r.theta_inj_e.abs();
            judge_a("K-81 噴いた質量", r.m_inj - inj.m_inj, 64.0, inj.m_inj * scale / inj.dtheta_inj);
            judge_a("K-81 噴射の始まり", wrap(r.theta_inj_s - inj.theta_inj), 64.0, scale);
            judge_a("K-81 噴射の終わり", wrap(r.theta_inj_e - inj.theta_inj - inj.dtheta_inj), 64.0, scale);
        }
        h.join().unwrap();
    });
}

/// K-78，K-82（判定 C eps_cyc）：層流燃焼速度を固定（0.8 m/s）にした直噴の 1 気筒と管（全開，3000 rpm）が，完全なサイクル 10 までに周期定常に分類され（K-78），
/// その 1 サイクルで，排気弁を出た気体の全体の当量比と，点火の時点の当量比 × TR の相対の差が ε_cyc 以下（K-82）．1 つの運転で 2 つを確かめる（verify の時間を抑えるため）．
#[test]
fn k78_k82_e_x02_e_x03_e_i05_steady_trapping_ratio() {
    let inj = Injection { m_inj: M_INJ, ..Default::default() };
    let mut s = di_system_comb(inj, P_ATM, Combustion { s_l_fixed: Some(0.8), ..Default::default() });
    run_cycles(&mut s, 11);
    for r in s.cylinder(0).cycle_series() {
        println!("K-82 サイクル {}：IMEP {:.5} MPa，φ_c {:.6}，TR {:.6}，φ_ex {:.6}，m_sc {:.3e} kg，m_a,in {:.4e} kg", r.cycle, r.imep / 1e6, r.phi_c, r.tr, r.phi_ex, r.m_sc, r.m_a_in);
    }
    assert_eq!(s.cylinder(0).cycle_class(8, EPS_CYC), Some(CycleClass::Steady), "K-78：周期定常にならない");
    let r = s.cylinder(0).last_cycle().unwrap();
    let rel = (r.phi_ex - r.phi_c * r.tr).abs() / (r.phi_c * r.tr);
    println!("K-82：φ_ex {:.6}，φ_c TR {:.6}，相対の差 {rel:.3e}", r.phi_ex, r.phi_c * r.tr);
    assert!(rel <= EPS_CYC, "K-82：φ_ex と φ_c TR の差 {rel:.3e} が ε_cyc を超える");
}

/// 保存：直噴（燃焼，壁の熱，反応あり）の 1 気筒と管の閉じた系．質量，元素，全エネルギーの変化が，噴いた分の入りと −W − Q に合う（判定 A）．
#[test]
fn conservation_injection_system() {
    let g = RealGas::default();
    let n = N_TEST;
    let mk = || {
        let mut c = PipeConfig::uniform(air(), n, 0.3, 0.04);
        c.real = Some(g.clone());
        c.reactions = true;
        c
    };
    let rho = rho_pt(&g, P_ATM, 330.0, &Y_AIR);
    let init = vec![Prim { rho, u: 0.0, p: P_ATM, y: Y_AIR }; n];
    let mut en = Engine::new(3000.0);
    en.theta0 = PI;
    // 閉じた管の系は入る空気が少ない（筒内 0.41 g）ので，当量比がほぼ 1 になる量にする
    let inj = Injection { m_inj: 2.5e-5, ..Default::default() };
    let closed = Link::Fixed(EndConfig::closed());
    let mut s = System::build(SystemParts {
        pipes: vec![(mk(), init.clone()), (mk(), init)],
        cylinders: vec![(cyl(Some(Combustion::default()), Some(inj), 0.009), CylinderInit { p: P_ATM, t: 330.0, y: Y_AIR, burned: None })],
        links: vec![[closed, Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, closed]],
        engine: Some(en),
        ..Default::default()
    })
    .unwrap();
    let a = s.totals();
    let c = s.cylinder(0);
    let (w0, q0, i0, h_fl) = (c.work_total(), c.heat_total(), c.injected_total(), c.liquid_enthalpy());
    let omega = 3000.0 * PI / 30.0;
    s.step(CYCLE / omega).unwrap();
    let b = s.totals();
    let c = s.cylinder(0);
    let (work, heat, injected) = (c.work_total() - w0, c.heat_total() - q0, c.injected_total() - i0);
    let bs = c.burn_state();
    println!("保存（直噴）：噴いた質量 {injected:.6e} kg，液体の残り {:.3e} kg，仕事 {work:.3} J，壁への熱 {heat:.3} J，η_b {:.5}", c.liquid_fuel(), bs.eta_b);
    assert!(bs.eta_b > 0.9 && (injected - inj.m_inj).abs() < 1e-9 * inj.m_inj, "噴いて燃えていない");
    let elem = |t: &[f64; 8]| {
        let y: [f64; NY] = [t[2], 0.0, t[4], t[5] + t[3], t[6], t[7]];
        g.elements(&y).0
    };
    let n_ops = s.steps() as f64 * 3.0 * 60.0;
    judge_a("保存（直噴の系の質量 − 噴いた分）", b[0] - a[0] - injected, n_ops, a[0]);
    judge_a("保存（直噴の系の全エネルギー − 噴いた分 ＋ 仕事 ＋ 熱）", b[1] - a[1] - injected * h_fl + work + heat, n_ops, a[1].abs() * 20.0 + work.abs() * 1e3 + (injected * h_fl).abs() * 1e3);
    let mut add = [0.0; 8];
    add[3] = injected;
    let (ea, eb, ei) = (elem(&a), elem(&b), elem(&add));
    for i in 0..4 {
        judge_a(&format!("保存（直噴の系の元素 {i} − 噴いた分）"), eb[i] - ea[i] - ei[i], n_ops, ea[i].abs().max(ei[i].abs()).max(1e-300));
    }
}

/// 測ること（S-11 の 1〜3）：直噴と予混合，噴射の始まり，scavenging（予測として記録．判定しない）．
#[test]
#[ignore]
fn measure_injection() {
    let base = Injection { m_inj: M_INJ, ..Default::default() };
    let cases: Vec<(String, Injection, f64, bool)> = vec![
        ("予混合 φ 1".into(), base, P_ATM, true),
        ("直噴 吸気上死点後 20°".into(), Injection { theta_inj: 380f64.to_radians(), ..base }, P_ATM, false),
        ("直噴 吸気上死点後 80°".into(), base, P_ATM, false),
        ("直噴 吸気上死点後 180°".into(), Injection { theta_inj: 540f64.to_radians(), ..base }, P_ATM, false),
        ("直噴 吸気弁が閉じた後（620°）".into(), Injection { theta_inj: 620f64.to_radians(), ..base }, P_ATM, false),
        ("scavenging：吸気 1.5 気圧，直噴 80°".into(), Injection { m_inj: 1.5 * M_INJ, ..base }, 1.5 * P_ATM, false),
    ];
    std::thread::scope(|sc| {
        let hs: Vec<_> = cases
            .into_iter()
            .map(|(name, inj, p_in, premix)| {
                sc.spawn(move || {
                    let t0 = std::time::Instant::now();
                    let mut s = di_system_full(inj, p_in, premix, None, Combustion::default(), 20);
                    run_cycles(&mut s, 8);
                    let r = s.cylinder(0).last_cycle().unwrap();
                    format!(
                        "{name}（8 サイクル {:.1} s）：IMEP {:.4} MPa，吸気弁が閉じた時点の空気 {:.4e} kg，温度 {:.2} K，φ_c {:.4}，m_sc {:.3e} kg，TR {:.5}，φ_ex {:.4}，吸気弁の逆流 {:.3e} kg，分類 {:?}",
                        t0.elapsed().as_secs_f64(),
                        r.imep / 1e6,
                        r.m_a_ivc,
                        r.t_ivc,
                        r.phi_c,
                        r.m_sc,
                        r.tr,
                        r.phi_ex,
                        r.backflow_in,
                        s.cylinder(0).cycle_class(4, EPS_CYC)
                    )
                })
            })
            .collect();
        for h in hs {
            println!("{}", h.join().unwrap());
        }
    });
}

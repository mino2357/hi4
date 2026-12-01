//! 段階 3c の物理テスト（S-10：サイクル変動の記録と分類）．関数の名前は確かめることの番号（K-nn）で始める．

mod common;
use common::*;
use hi4_core::cylinder::laminar_speed;
use hi4_core::thermo::{RealGas, Warm};
use hi4_core::{classify, CamPhase, Combustion, CycleClass, CylinderConfig, CylinderInit, CylinderWall, EndConfig, Engine, Geometry, Link, PipeConfig, Prim, System, SystemParts, Valve, NY};
use std::f64::consts::PI;

const P_ATM: f64 = 101_325.0;
const EPS_CYC: f64 = 1e-3;

fn geom() -> Geometry {
    Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }
}

fn valve(open_deg: f64, lmax: f64, d: f64) -> Valve {
    Valve { theta_o: open_deg.to_radians(), duration: 240f64.to_radians(), lmax, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) }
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

fn cyl(comb: Combustion, wall: bool, lift: f64) -> CylinderConfig {
    CylinderConfig { name: "気筒".into(), geom: geom(), offset: 0.0, intake: valve(350.0, lift, 0.033), exhaust: valve(140.0, lift, 0.028), combustion: Some(comb), wall: wall.then(CylinderWall::default), injection: None }
}

/// 1 気筒と吸排気の管（各 0.3 m，20 セル．端は容器）．吸気の容器は `p_in`，当量比 `phi` の予混合気．
/// 試験は管を 14 セルにする（小さい容積の決まり K-52 が許す最も粗い大きさ．テストの時間を抑えるため）．測ることと長い試験は 20 セル．
fn firing_system(comb: Combustion, p_in: f64, phi: f64) -> System {
    firing_system_with(comb, p_in, phi, 14, 0.5)
}

/// 管のセルの数 `n` と，クランク角の刻みの上限 `dmax` [°] を変えた形（速い試験に使う）．
fn firing_system_with(comb: Combustion, p_in: f64, phi: f64, n: usize, dmax: f64) -> System {
    let g = RealGas::default();
    let y = premixed(&g, phi);
    let mk = || {
        let mut c = PipeConfig::uniform(air(), n, 0.3, 0.04);
        c.real = Some(g.clone());
        c.reactions = true;
        c
    };
    let rho_i = rho_pt(&g, p_in, 300.0, &y);
    let rho_e = rho_pt(&g, P_ATM, 300.0, &hi4_core::Y_AIR);
    let mut en = Engine::new(3000.0);
    en.theta0 = PI;
    en.dtheta_max = dmax.to_radians();
    let intake = Link::Fixed(EndConfig { psi: 1.0, p0: p_in, t0: 300.0, y0: y });
    let exhaust = Link::Fixed(EndConfig { psi: 1.0, p0: P_ATM, t0: 300.0, y0: hi4_core::Y_AIR });
    System::build(SystemParts {
        pipes: vec![(mk(), vec![Prim { rho: rho_i, u: 0.0, p: p_in, y }; n]), (mk(), vec![Prim { rho: rho_e, u: 0.0, p: P_ATM, y: hi4_core::Y_AIR }; n])],
        cylinders: vec![(cyl(comb, true, 0.009), CylinderInit { p: p_in, t: 330.0, y, burned: None })],
        links: vec![[intake, Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, exhaust]],
        engine: Some(en),
        ..Default::default()
    })
    .unwrap()
}

fn run_cycles(s: &mut System, n: usize) {
    let omega = 3000.0 * PI / 30.0;
    for _ in 0..n {
        s.step(4.0 * PI / omega).unwrap();
    }
}

fn state_finite(s: &System) -> bool {
    let st = s.cylinder(0).state_now();
    let (m, u, y) = s.cylinder(0).totals();
    [st.p, st.t_u, m, u].iter().chain(y.iter()).all(|x| x.is_finite()) && st.p > 0.0 && st.t_u > 0.0
}

/// K-76：コアのソースに乱数，時刻，順序が乱数で決まる表の呼び出しが無い．同じ設定から 2 回計算した 3 サイクルの記録と最後の状態が，ビットまで同じ．
#[test]
fn k76_e_x02_e_x03_deterministic() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    let bad = ["rand", "random", "thread_rng", "getrandom", "SystemTime", "Instant", "RandomState", "HashMap", "HashSet"];
    let mut found = vec![];
    for e in std::fs::read_dir(&dir).unwrap() {
        let p = e.unwrap().path();
        let text = std::fs::read_to_string(&p).unwrap();
        for tok in text.split(|c: char| !(c.is_alphanumeric() || c == '_')) {
            if bad.contains(&tok) {
                found.push(format!("{}：{tok}", p.display()));
            }
        }
    }
    assert!(found.is_empty(), "K-76：乱数か時刻の呼び出しがある：{found:?}");
    let run = || {
        let mut s = firing_system(Combustion::default(), P_ATM, 1.0);
        run_cycles(&mut s, 3);
        let rec: Vec<String> = s.cylinder(0).cycle_series().map(|r| format!("{r:?}")).collect();
        (rec, format!("{:?} {:?}", s.cylinder(0).totals(), s.cylinder(0).state_now()), format!("{:?}", s.pipe(1).prim(10)))
    };
    let (a, b) = std::thread::scope(|sc| {
        let h = sc.spawn(run);
        (run(), h.join().unwrap())
    });
    assert_eq!(a.0.len(), 3);
    assert_eq!(a, b, "K-76：2 回の計算が違う");
}

/// K-77：燃える割合が 0 のサイクル（失火）でも，状態が有限のまま進む．燃料の無い気体で 4 サイクル．燃える運転の途中の 1 サイクルを失火にして，次から燃焼に戻る．
#[test]
fn k77_e_x03_misfire_finite() {
    std::thread::scope(|sc| {
        let a = sc.spawn(|| {
            let mut s = firing_system(Combustion::default(), P_ATM, 0.0);
            run_cycles(&mut s, 4);
            assert!(state_finite(&s), "K-77：燃料の無い気体で状態が有限でない");
            let r: Vec<_> = s.cylinder(0).cycle_series().copied().collect();
            assert!(r.iter().skip(1).all(|r| r.misfire && r.eta_b == 0.0), "K-77：燃料が無いのに失火にならない：{r:?}");
        });
        let mut s = firing_system(Combustion::default(), P_ATM, 1.0);
        run_cycles(&mut s, 2);
        s.cylinder_mut(0).cfg.combustion.as_mut().unwrap().s_l_fixed = Some(0.0);
        run_cycles(&mut s, 1);
        s.cylinder_mut(0).cfg.combustion.as_mut().unwrap().s_l_fixed = None;
        run_cycles(&mut s, 2);
        assert!(state_finite(&s), "K-77：失火の後に状態が有限でない");
        let r: Vec<_> = s.cylinder(0).cycle_series().copied().collect();
        for x in &r {
            println!("K-77 サイクル {}：IMEP {:.4} MPa，η_b {:.4}，失火 {}", x.cycle, x.imep / 1e6, x.eta_b, x.misfire);
        }
        assert!(r.iter().any(|x| x.misfire), "K-77：失火のサイクルが無い");
        let last = r.last().unwrap();
        assert!(!last.misfire && last.eta_b > 0.99, "K-77：失火の後に燃焼に戻らない：{last:?}");
        a.join().unwrap();
    });
}

/// 長い試験（K-78．予混合）：層流燃焼速度を固定（0.8 m/s）にした 1 気筒と管（全開，3000 rpm）が，10 サイクル以内に周期定常に分類される（判定 C eps_cyc）．
/// K-78 の照合は，直噴の運転で K-82 と一緒に確かめる `k78_k82_…`（stage_3d）．
#[test]
fn long_k78_premixed_fixed_speed_steady() {
    let comb = Combustion { s_l_fixed: Some(0.8), ..Default::default() };
    let mut s = firing_system_with(comb, P_ATM, 1.0, 20, 0.5);
    // 初めの記録（サイクル 0）は，始めから最初の吸気弁の閉じまでの部分．完全なサイクル 1〜10 の 10 サイクルまで回す
    run_cycles(&mut s, 11);
    let r: Vec<_> = s.cylinder(0).cycle_series().copied().collect();
    for x in &r {
        println!("K-78 サイクル {}：IMEP {:.6} MPa，η_b {:.5}，x_b,IVC {:.5}", x.cycle, x.imep / 1e6, x.eta_b, x.xb_ivc);
    }
    let c = s.cylinder(0).cycle_class(8, EPS_CYC);
    assert_eq!(c, Some(CycleClass::Steady), "K-78：周期定常に分類されない");
}

/// K-79：作った系列で，分類が定義どおり（一定，交互，交互に小さな揺れ，不規則，平均が 0，境目，短い系列）．
#[test]
fn k79_e_x03_classification() {
    let alt = |a: f64, b: f64, jitter: f64| -> Vec<f64> { (0..8).map(|k| (if k % 2 == 0 { a } else { b }) + jitter * ((k * 7 % 5) as f64 - 2.0)).collect() };
    let cases: Vec<(&str, Vec<f64>, Option<CycleClass>)> = vec![
        ("一定", vec![1.2e6; 8], Some(CycleClass::Steady)),
        ("交互", alt(1.0e6, 1.1e6, 0.0), Some(CycleClass::Period2)),
        ("交互に小さな揺れ", alt(1.0e6, 1.1e6, 100.0), Some(CycleClass::Period2)),
        ("不規則", vec![1.0e6, 1.1e6, 0.9e6, 1.05e6, 0.95e6, 1.2e6, 1.0e6, 0.8e6], Some(CycleClass::Other)),
        ("平均が 0 の交互", alt(-1.0e5, 1.0e5, 0.0), Some(CycleClass::Period2)),
        ("すべて 0", vec![0.0; 8], Some(CycleClass::Steady)),
        ("境目（差がちょうど ε × 平均）", vec![1.0, 1.0 + 1.0 / 1024.0, 1.0, 1.0 + 1.0 / 1024.0], None),
        ("短い", vec![1.0; 3], None),
    ];
    for (name, x, want) in cases {
        let got = classify(&x, EPS_CYC);
        if name.starts_with("境目") {
            // 平均 m に対し差 d = 1/1024：d ≤ ε m となる ε でちょうど周期定常，わずかに小さい ε では周期 2
            let m = x.iter().sum::<f64>() / 4.0;
            let e = (1.0 / 1024.0) / m;
            assert_eq!(classify(&x, e * (1.0 + 1e-12)), Some(CycleClass::Steady), "K-79：{name}");
            assert_eq!(classify(&x, e * (1.0 - 1e-12)), Some(CycleClass::Period2), "K-79：{name}");
            continue;
        }
        assert_eq!(got, want, "K-79：{name}");
    }
}

/// K-136：層流燃焼速度の極限（判定 A）と，燃える割合が S_L → 0 で連続に 0 に近づくこと．記録の η_b と実際に移った質量が同じ．
#[test]
fn k136_e_x07_e_x02_e_x03_limits() {
    let c = Combustion::default();
    let s = laminar_speed(&c, c.phi_m, c.t_ref, c.p_ref, 0.0);
    judge_a("K-136 S_L = B_m", s - c.b_m, 4.0, c.b_m);
    let s0 = laminar_speed(&c, c.phi_m, c.t_ref, c.p_ref, 1.0 / 2.1);
    judge_a("K-136 x_b,IVC = 1/2.1 で S_L = 0", s0, 4.0, c.b_m);
    // 弁を閉じた筒内（下死点 1 気圧 330 K から，3000 rpm，壁の熱なし）で，S_L を固定して小さくしていく
    let g = RealGas::default();
    // 粗い列（0.5〜0.03 m/s）と，燃えなくなる境目の近くの細かい列（0.03〜0.026 m/s）
    let mut speeds: Vec<f64> = (0..32).map(|k| 0.5 * (0.03_f64 / 0.5).powf(k as f64 / 32.0)).collect();
    speeds.extend((0..=24).map(|k| 0.03 - 0.004 * k as f64 / 24.0));
    let res: Vec<(f64, f64, f64, bool, bool)> = std::thread::scope(|sc| {
        let hs: Vec<_> = speeds
            .iter()
            .map(|&sl| {
                let g = g.clone();
                sc.spawn(move || {
                    let mut en = Engine::new(3000.0);
                    en.theta0 = PI;
                    let comb = Combustion { s_l_fixed: Some(sl), ..Default::default() };
                    let y = premixed(&g, 1.0);
                    let mut s = System::build(SystemParts { cylinders: vec![(cyl(comb, false, 0.0), CylinderInit { p: P_ATM, t: 330.0, y, burned: None })], engine: Some(en), real: Some(g), ..Default::default() }).unwrap();
                    while s.theta() < 4.0 * PI + 150f64.to_radians() {
                        s.step_once(f64::INFINITY).unwrap();
                    }
                    let b = s.cylinder(0).burn_state();
                    assert_eq!(b.phase, 3, "燃焼が終わらない（S_L {sl}）");
                    let (m, _, ym) = s.cylinder(0).totals();
                    let moved = (ym[2] + ym[3]) / m;
                    (sl, b.eta_b, moved, b.late, b.eta_b < c.seed)
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let mut prev = f64::INFINITY;
    for &(sl, eta, moved, late, small) in &res {
        println!("K-136 S_L {sl:.5} m/s：η_b {eta:.6e}，移った質量の割合 {moved:.6e}（差 {:+.2e}），着火遅れが越えた {late}，1 ゾーンのまま {small}", moved - eta);
        // 燃焼が Wiebe の終わりまで進む間は η_b = 1 − e^{−a_W} で一定（θ_e − θ_s と Δθ_b の比の丸めの分だけ揺れる）
        assert!(eta <= prev + 1e-14, "K-136：S_L を小さくしたのに η_b が増える（S_L {sl}）");
        prev = eta;
        if small {
            judge_a("K-136 小さな燃焼の記録と移った質量", moved - eta, 16.0, eta.max(f64::MIN_POSITIVE));
        }
    }
    let tail: Vec<_> = res.iter().filter(|r| r.1 > 0.0 && r.1 < 1e-3).collect();
    assert!(tail.len() >= 3 && tail.iter().any(|r| r.1 < 1e-8), "K-136：η_b が 1e-3 より下で 0 へ続いていない：{tail:?}");
    assert!(res.last().unwrap().1 == 0.0 && res.last().unwrap().3, "K-136：いちばん小さい S_L で燃えている");
}

/// 測ること（S-10 の 1）：系列と分類（予測として記録．判定しない）．
#[test]
#[ignore]
fn measure_cycle_series() {
    let conds = [("全開 φ 1", P_ATM, 1.0), ("吸気 0.5 気圧（残留ガスが多い）", 0.5 * P_ATM, 1.0), ("薄い φ 0.7", P_ATM, 0.7)];
    std::thread::scope(|sc| {
        let hs: Vec<_> = conds
            .iter()
            .map(|&(name, p_in, phi)| {
                sc.spawn(move || {
                    let t0 = std::time::Instant::now();
                    let mut s = firing_system_with(Combustion::default(), p_in, phi, 20, 0.5);
                    let omega = 3000.0 * PI / 30.0;
                    let mut err = None;
                    for _ in 0..20 {
                        if let Err(e) = s.step(4.0 * PI / omega) {
                            err = Some(format!("{e:?}（クランク角 {:.1}°）", s.theta().to_degrees()));
                            break;
                        }
                    }
                    let mut out = format!("{name}（{:.1} s）{}\n", t0.elapsed().as_secs_f64(), err.map(|e| format!("：止まった {e}")).unwrap_or_default());
                    for r in s.cylinder(0).cycle_series() {
                        out += &format!("  サイクル {:2}：IMEP {:.5} MPa，x_b,IVC {:.5}，η_b {:.5}，S_L {:.4} m/s，失火 {}，遅れ {}\n", r.cycle, r.imep / 1e6, r.xb_ivc, r.eta_b, r.s_l, r.misfire, r.late);
                    }
                    out += &format!("  分類（最近の 8 サイクル，ε_cyc 1e-3）：{:?}\n", s.cylinder(0).cycle_class(8, EPS_CYC));
                    out
                })
            })
            .collect();
        for h in hs {
            println!("{}", h.join().unwrap());
        }
    });
}


/// K-35（S-02 の手順 4，5）：段階 3c で止まった管端の入力（排気弁がほぼ閉じた所．開口の比 2e-6）をそのまま解くと，解が求まる．
/// 直す前（50 回で，区間が縮まない Newton の一歩を続けた）は NotConverged．
#[test]
fn k35_e_e02_e_e07_nearly_closed_valve() {
    use hi4_core::end::EndConfig as E;
    use hi4_core::flux::Prim as P;
    use hi4_core::gas::Gas;
    let c = P { rho: 0.34779953410537945, u: -0.13631045822417365, p: 117086.37912184384, y: [0.006343344784777901, 0.0004373824157799336, 0.9291528928836537, 0.0640663799157809, 0.00022076837306721404, 0.002808892978222056] };
    let e = E { psi: 1.9869628753008702e-6, p0: 77128.59645352246, t0: 823.6603890959238, y0: [0.23133798499689254, 0.015951074736220233, 0.7041582526715336, 0.048552687595340475, 0.00016743239413415697, 0.002128718735693014] };
    let gas = Gas { gamma: 1.2818436601671388, r: 287.58405234191497, mu: 1.8e-5, pr: 0.71 };
    let gv = Gas { gamma: 1.300071108012044, r: 284.4092273171629, mu: 1.8e-5, pr: 0.71 };
    let h_out = |rho: f64, p: f64| gas.gamma / (gas.gamma - 1.0) * p / rho;
    let r = hi4_core::end::solve(&gas, &gv, &c, &e, 117167.7209125556, h_out, gv.cp() * e.t0);
    let st = r.unwrap_or_else(|f| panic!("K-35：解が求まらない：{f:?}"));
    println!("K-35 ほぼ閉じた弁：p_b {:.6} Pa，反復 {} 回，流束 {:.4e}", st.p_b, st.iters, st.flux.m);
}

/// 長い試験（K-35）：燃焼のある 1 気筒と管（全開，3000 rpm，φ 1）を 20 サイクル回しても，管端の方程式が求まらずに止まることが無い．
/// 直す前は 18 サイクル目（0.731 s）に排気弁の管端で止まった．普段の verify では走らせない（npm run verify:long）．K-35 の照合は `k35_e_e02_e_e07_nearly_closed_valve`．
#[test]
fn long_k35_firing_20_cycles() {
    let mut s = firing_system_with(Combustion::default(), P_ATM, 1.0, 20, 0.5);
    let omega = 3000.0 * PI / 30.0;
    for k in 0..20 {
        if let Err(e) = s.step(4.0 * PI / omega) {
            panic!("K-35：{k} サイクル目に止まった：{e:?}");
        }
    }
    let r = s.cylinder(0).last_cycle().unwrap();
    println!("K-35 20 サイクル：IMEP {:.5} MPa，分類 {:?}", r.imep / 1e6, s.cylinder(0).cycle_class(8, EPS_CYC));
}


//! 段階 5d の物理テスト（S-23：インタークーラ）．関数の名前は確かめることの番号（K-nn）で始める．

mod common;
use common::*;
use hi4_core::thermo::RealGas;
use hi4_core::turbo::{ic_efficiency, IcProbe};
use hi4_core::{Engine, Gas, Intercooler, Link, Pipe, System, SystemParts, VolumeConfig, VolumeInit, VolumeValve, Y_AIR};
use std::f64::consts::PI;

const P_ATM: f64 = 101_325.0;
const TOL: f64 = 1e-8;
const DP: f64 = 20.0;
const GRIDS: [usize; 3] = [6, 12, 24];

/// 中心部の管だけ（両端は容器）を定常まで進め，入口と出口の面のよどみの温度（面の全 enthalpy の流束 ÷ 質量流束 ÷ c_p）と，
/// 端のセルの圧力，質量流束 G = ṁ/A を返す（比熱が一定の気体．粘性係数が一定なので Re は管に沿って一定）．
fn core_steady(n: usize, t_in: f64, tw: f64, dp: f64) -> (f64, f64, f64, f64, f64) {
    let ic = Intercooler { tw, ..Intercooler::default() };
    let mut cfg = ic.core(air(), ic.length / n as f64);
    cfg.left = vessel(1.0, P_ATM + dp, t_in);
    cfg.right = vessel(1.0, P_ATM, tw);
    let rho0 = P_ATM / (air().r * t_in);
    let mut p: Pipe = pipe_with(cfg, |_| (rho0, 0.0, P_ATM, y_air()));
    run_to_steady(&mut p, 0.01, 5.0, TOL, |p| p.end_flux_value(false).0.m);
    let cp = air().cp();
    let (fl, area) = p.end_flux_value(true);
    let (fr, _) = p.end_flux_value(false);
    (fl.e / fl.m / cp, fr.e / fr.m / cp, p.prim(0).p, p.prim(n - 1).p, fl.m * area / area)
}

/// K-114（判定 B）：インタークーラの寸法の中心部の管の定常の流れ（Mach 0.02 の大きさ．層流）で，
/// (T_out − T_w)/(T_in − T_w) が exp(−St·4L/D_h)（St = 3.66/(Re·Pr)．E-F04 の層流）に，圧力損失が 4f(L/D_h)ρu²/2（f = 14.2/Re．E-F03 の層流）に，格子とともに収束する．
#[test]
fn k114_e_f05_intercooler_core() {
    let g: Gas = air();
    let ic = Intercooler::default();
    let (l, d) = (ic.length, ic.d_h);
    // 温度：入口 400 K，壁温 320 K
    let mut errs_t = [0.0; 3];
    let mut errs_p = [0.0; 3];
    for (k, n) in GRIDS.into_iter().enumerate() {
        let t0 = std::time::Instant::now();
        let (t0_in, t0_out, _, _, gflux) = core_steady(n, 400.0, 320.0, DP);
        let re = gflux * d / g.mu;
        let st = 3.66 / (re * g.pr);
        let theta = (t0_out - 320.0) / (t0_in - 320.0);
        let exact = (-st * 4.0 * l / d).exp();
        let rho = P_ATM / (g.r * 0.5 * (t0_in + t0_out));
        println!("K-114 温度 {n} セル：Re {re:.0}，Mach {:.4}，θ {theta:.6}，式 {exact:.6}，入口 {t0_in:.3} K，出口 {t0_out:.3} K", gflux / rho / (g.gamma * g.r * 0.5 * (t0_in + t0_out)).sqrt());
        assert!(re < 2100.0, "層流でない");
        errs_t[k] = (theta - exact).abs() / exact;
        // 圧力損失：熱の出入りの無い流れ（入口と壁温を 300 K）
        let (_, _, p0, p1, gf) = core_steady(n, 300.0, 300.0, DP);
        let re = gf * d / g.mu;
        let f = 14.2 / re;
        let rho = P_ATM / (g.r * 300.0);
        // 端のセルの中心の間の長さ L(1 − 1/n) での損失
        let dp_exact = 4.0 * f * (l * (1.0 - 1.0 / n as f64) / d) * gf * gf / (2.0 * rho);
        println!("K-114 圧力損失 {n} セル：Re {re:.0}，Δp {:.4} Pa，式 {dp_exact:.4} Pa", p0 - p1);
        errs_p[k] = ((p0 - p1) - dp_exact).abs() / dp_exact;
        println!("  （{:.1} s）", t0.elapsed().as_secs_f64());
    }
    judge_b("K-114 温度の比", errs_t, 1.0, 1e-3);
    // 圧力損失は，層流の摩擦の圧力の分布が線形で格子の誤差がほぼ無く，式が省いている分（Mach 数の 2 乗の大きさ．5e-5 の大きさ）で一定（測った）
    judge_b("K-114 圧力損失", errs_p, 1.0, 1e-4);
}

/// E-IC01 の定義どおり（判定 A）：入口の容積（400 K）→ 中心部 → 出口のタンク → 弁 → 大気の系（気筒の無い回転．3000 rpm）で，記録した効率が
/// 記録した入口と出口の平均の温度から E-IC01 で求めた値とちょうど同じで，定常に近い流れで K-114 の式の値（1 − θ）に近い．「無い」の決まり（作った値）．
#[test]
fn k114_e_ic01_efficiency_record() {
    let ic = Intercooler::default();
    let mut cfg = ic.core(air(), ic.length / 12.0);
    cfg.left = vessel(1.0, P_ATM, 300.0);
    cfg.right = vessel(1.0, P_ATM, 300.0);
    let rho = P_ATM / (air().r * 300.0);
    let vol = |name: &str, v: f64, p: f64, t: f64| (VolumeConfig { name: name.into(), volume: v, wall: None }, VolumeInit { p, t, y: Y_AIR });
    let mut s = System::build(SystemParts {
        pipes: vec![(cfg, vec![hi4_core::Prim { rho, u: 0.0, p: P_ATM, y: Y_AIR }; 12])],
        links: vec![[Link::Volume { index: 0, psi: 1.0 }, Link::Volume { index: 1, psi: 1.0 }]],
        volumes: vec![vol("入口", 1e9, P_ATM + 2000.0, 400.0), vol("出口のタンク", 1e-3, P_ATM, 300.0), vol("大気", 1e9, P_ATM, 300.0)],
        valves: vec![VolumeValve { a: 1, b: 2, area: 1e-3 }],
        intercooler: Some(IcProbe { pipe: 0, tank_in: 0, tank_out: 1, tw: ic.tw }),
        engine: Some(Engine::new(3000.0)),
        ..Default::default()
    })
    .unwrap();
    for _ in 0..20 {
        s.step(4.0 * PI / (3000.0 * PI / 30.0)).unwrap();
    }
    let rec: Vec<_> = s.ic_series().copied().collect();
    let r = *rec.last().unwrap();
    println!("E-IC01：{r:?}");
    assert_eq!(r.eps, ic_efficiency(r.t_in, r.t_out, ic.tw), "E-IC01：記録した効率が記録した温度からの値と違う");
    let e = r.eps.expect("効率");
    assert!(e > 0.0 && e < 1.0 && r.dp_core > 0.0, "E-IC01：効率が 0〜1 の外か，圧力損失が正でない");
    // 「無い」の決まり
    assert_eq!(ic_efficiency(None, Some(330.0), 320.0), None);
    assert_eq!(ic_efficiency(Some(320.5), Some(320.2), 320.0), None, "入口の温度が壁温の近くで「無い」にならない");
    assert_eq!(ic_efficiency(Some(400.0), Some(340.0), 320.0), Some(0.75));
    assert_eq!(hi4_core::exhaust_mean(1.0, 0.0, 1.0), None, "正味の流量 0 で「無い」にならない");
}

/// 保存（判定 A．S-23 のテストの 3）：4 気筒の過給の系（インタークーラあり）の大気の端を閉じ，気筒 1 が燃える 100° の間で，質量と元素が変わらず，
/// 全エネルギーの変化と軸の仕事の和が −W − Q_w − (1 − η_m)∫P_t dt ＋ 中心部の壁から入った熱に合う．
#[test]
fn conservation_inline4_turbo_intercooler() {
    use hi4_core::{CamPhase, Combustion, CylinderConfig, CylinderWall, Dynamics, Dyno, Geometry, IgnitionControl, Inline4, Injection, TurboSetup, Valve};
    let g = RealGas::default();
    let valve = |o: f64, l: f64, d: f64| Valve { theta_o: o.to_radians(), duration: 240f64.to_radians(), lmax: l, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) };
    let comb = Combustion { control: Some(IgnitionControl::default()), ..Default::default() };
    let c = CylinderConfig { name: "気筒".into(), geom: Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }, offset: 0.0, intake: valve(350.0, 0.009, 0.033), exhaust: valve(140.0, 0.009, 0.028), combustion: Some(comb), wall: Some(CylinderWall::default()), injection: Some(Injection { phi_target: Some(1.0), ..Default::default() }) };
    let mut e = Inline4::new(c, Y_AIR, Some(g.clone()));
    e.reactions = true;
    e.dynamics = Some(Dynamics::new(Dyno::Fixed));
    e.turbo = Some(TurboSetup { intercooler: Some(Intercooler { tw: 280.0, ..Intercooler::default() }), ..TurboSetup::default() });
    e.closed_ends = true;
    e.theta0 = (-30f64).to_radians() + 4.0 * PI;
    let mut s = e.build().unwrap();
    let a = s.totals();
    let w0: f64 = (0..4).map(|n| s.cylinder(n).work_total()).sum();
    let q0: f64 = (0..4).map(|n| s.cylinder(n).heat_total()).sum();
    s.step(100f64.to_radians() / (3000.0 * PI / 30.0)).unwrap();
    let b = s.totals();
    let work: f64 = (0..4).map(|n| s.cylinder(n).work_total()).sum::<f64>() - w0;
    let heat: f64 = (0..4).map(|n| s.cylinder(n).heat_total()).sum::<f64>() - q0;
    let q_ic = s.pipe(Inline4::PIPE_IC).wall_heat_total();
    let (ws, wt) = (s.shaft_work(), s.turbine_work());
    println!("保存（インタークーラ）：仕事 {work:.3} J，壁への熱 {heat:.3} J，インタークーラの壁から {q_ic:.4} J，軸の仕事 {ws:.4} J，∫P_t dt {wt:.4} J");
    assert!(q_ic != 0.0, "インタークーラの壁の熱が無い");
    let n_ops = s.steps() as f64 * 3.0 * 200.0;
    judge_a("保存（インタークーラの質量）", b[0] - a[0], n_ops, a[0]);
    judge_a("保存（インタークーラのエネルギー）", (b[1] - a[1]) + ws + work + heat + (1.0 - 0.95) * wt - q_ic, n_ops, a[1].abs() + work.abs() + heat.abs());
    let elem = |t: &[f64; 8]| g.elements(&[t[2], 0.0, t[4], t[5] + t[3], t[6], t[7]]).0;
    let (ea, eb) = (elem(&a), elem(&b));
    for k in 0..4 {
        judge_a(&format!("保存（インタークーラの元素 {k}）"), eb[k] - ea[k], n_ops, ea.iter().cloned().fold(0.0, f64::max));
    }
}

/// 設定の誤り（S-23 のテストの 4）．
#[test]
fn k114_intercooler_config_errors() {
    use hi4_core::{CamPhase, CylinderConfig, Geometry, Inline4, TurboSetup, Valve};
    let valve = |o: f64| Valve { theta_o: o.to_radians(), duration: 240f64.to_radians(), lmax: 0.009, d_v: 0.03, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) };
    let c = CylinderConfig { name: "気筒".into(), geom: Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }, offset: 0.0, intake: valve(350.0), exhaust: valve(140.0), combustion: None, wall: None, injection: None };
    let base = Intercooler::default();
    let mk = |ic: Intercooler| {
        let mut e = Inline4::new(c.clone(), Y_AIR, None);
        e.turbo = Some(TurboSetup { intercooler: Some(ic), ..TurboSetup::default() });
        let r = e.build();
        if let Err(x) = &r {
            println!("誤り：{x:?}");
        }
        r.is_ok()
    };
    assert!(mk(base));
    for bad in [Intercooler { length: 0.0, ..base }, Intercooler { area: -1.0, ..base }, Intercooler { d_h: f64::NAN, ..base }, Intercooler { tw: 0.0, ..base }, Intercooler { kh: -1.0, ..base }, Intercooler { kf: f64::INFINITY, ..base }, Intercooler { v_out: 0.0, ..base }] {
        assert!(!mk(bad), "設定の誤りを通した：{bad:?}");
    }
}

fn log_line(name: &str, line: &str) {
    use std::io::Write;
    println!("{line}");
    if let Ok(dir) = std::env::var("HI4_OUT") {
        if let Ok(mut f) = std::fs::OpenOptions::new().create(true).append(true).open(format!("{dir}/{name}")) {
            let _ = writeln!(f, "{line}");
        }
    }
}

/// 測ること（S-23 の 1，2．予測として記録．判定しない．重いので手で走らせる）．
#[test]
#[ignore]
fn measure_intercooler() {
    use hi4_core::{CamPhase, Combustion, CylinderConfig, CylinderWall, Dynamics, Dyno, Geometry, IgnitionControl, Inline4, Injection, TurboSetup, Valve};
    // 2. 中心部だけの定常の流れ（比熱が一定，入口 400 K，壁温 320 K）：流量と効率，圧力損失
    for dp in [500.0, 1500.0, 3000.0] {
        let (t0_in, t0_out, p0, p1, gf) = core_steady(24, 400.0, 320.0, dp);
        let ic = Intercooler::default();
        log_line("intercooler.txt", &format!("中心部 差圧 {dp} Pa：流量 {:.4} kg/s，Re {:.0}，効率 {:.3}，端のセルの圧力の差 {:.0} Pa", gf * ic.area, gf * ic.d_h / air().mu, (t0_in - t0_out) / (t0_in - 320.0), p0 - p1));
    }
    // 1. 4 気筒（3000 rpm，全負荷，目標 150 kPa）でインタークーラの有無．10 サイクル
    std::thread::scope(|sc| {
        for with in [false, true] {
            sc.spawn(move || {
                let valve = |o: f64, l: f64, d: f64| Valve { theta_o: o.to_radians(), duration: 240f64.to_radians(), lmax: l, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) };
                let comb = Combustion { control: Some(IgnitionControl::default()), ..Default::default() };
                let c = CylinderConfig { name: "気筒".into(), geom: Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }, offset: 0.0, intake: valve(350.0, 0.009, 0.033), exhaust: valve(140.0, 0.009, 0.028), combustion: Some(comb), wall: Some(CylinderWall::default()), injection: Some(Injection { phi_target: Some(1.0), ..Default::default() }) };
                let mut e = Inline4::new(c, Y_AIR, Some(RealGas::default()));
                e.reactions = true;
                e.dynamics = Some(Dynamics::new(Dyno::Fixed));
                e.turbo = Some(TurboSetup { intercooler: with.then(Intercooler::default), ..TurboSetup::default() });
                let mut s = e.build().unwrap();
                let t0 = std::time::Instant::now();
                for k in 1..=10 {
                    s.step(4.0 * PI / (3000.0 * PI / 30.0)).unwrap();
                    let b = s.boost_series().last().copied();
                    let ic = s.ic_series().last().copied();
                    let r = s.cylinder(0).last_cycle();
                    log_line(
                        "intercooler.txt",
                        &format!(
                            "インタークーラ {with} サイクル {k}（{:.0} s）：過給圧 {:.2} kPa，{:.1} krpm，サージタンク {:.0} K，コンプレッサの出口 {:.0} K，体積効率 {:.3}，IMEP {:.3} MPa；{}",
                            t0.elapsed().as_secs_f64(),
                            b.map_or(f64::NAN, |b| b.p_boost / 1e3),
                            b.map_or(f64::NAN, |b| b.omega * 30.0 / PI / 1e3),
                            s.volume_state(0).t,
                            s.volume_state(2).t,
                            r.map_or(f64::NAN, |r| r.eta_v_atm),
                            r.map_or(f64::NAN, |r| r.imep / 1e6),
                            ic.map_or("―".into(), |c| format!("効率 {:?}，入口 {:?} K，出口 {:?} K，中心部の圧力損失 {:.2} kPa，脈動の振幅 入口 {:.2} kPa，出口 {:.2} kPa", c.eps, c.t_in, c.t_out, c.dp_core / 1e3, c.dp_in / 1e3, c.dp_out / 1e3))
                        ),
                    );
                }
            });
        }
    });
}

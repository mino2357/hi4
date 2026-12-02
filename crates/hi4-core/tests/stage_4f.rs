//! 段階 4f の物理テスト（S-18：A/F センサの出力）．関数の名前は確かめることの番号（K-nn）で始める．

mod common;
use common::*;
use hi4_core::sensor::mole_fractions;
use hi4_core::thermo::{RealGas, Warm};
use hi4_core::{AfSensor, CamPhase, Combustion, CylinderConfig, CylinderInit, CylinderWall, EndConfig, Engine, Geometry, Injection, Link, PipeConfig, Prim, SensorProbe, System, SystemParts, Valve, NY, Y_AIR};
use std::f64::consts::PI;

const CYCLE: f64 = 4.0 * PI;
const OMEGA: f64 = 3000.0 * PI / 30.0;
const P_ATM: f64 = 101_325.0;

fn rho_pt(g: &RealGas, p: f64, t: f64, y: &[f64; NY]) -> f64 {
    let mut w = Warm::default();
    let mut rho = p / (g.r_air() * t);
    for _ in 0..60 {
        rho = p / (g.props(t, rho, y, &mut w).unwrap().r * t);
    }
    rho
}

/// 当量比 phi の既燃ガス（希薄なら残りの空気を含む．CO と NO は 0）．
fn burned(g: &RealGas, phi: f64) -> [f64; NY] {
    let f = phi / (g.af_st() + phi);
    if phi <= 1.0 {
        let fa = f * g.af_st();
        [1.0 - f - fa, 0.0, fa, f, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0 - f, f, 0.0, 0.0]
    }
}

/// K-107（判定 A）：O₂，CO，H₂ のモル分率が 0 の気体でポンプ電流がちょうど 0．モデルの気体（量論の既燃ガス．CO が 0．600 K）でも丸めで 0．
#[test]
fn k107_e_af01_zero_current() {
    let g = RealGas::default();
    let s = AfSensor::new(&g);
    for p in [50e3, P_ATM, 300e3] {
        assert_eq!(s.pump_current_ss([0.0; 3], p), 0.0, "K-107：O₂，CO，H₂ が無いのに電流がある");
    }
    let y = burned(&g, 1.0);
    let rho = rho_pt(&g, P_ATM, 600.0, &y);
    let x = mole_fractions(&g, 600.0, rho, &y, &mut Warm::default()).unwrap();
    let ip = s.pump_current_ss(x, P_ATM);
    println!("K-107 量論の既燃ガス（600 K）：モル分率 O₂ {:.3e}，CO {:.3e}，H₂ {:.3e}，電流 {ip:.3e} A", x[0], x[1], x[2]);
    judge_a("K-107 量論の既燃ガスの電流", ip, 64.0, s.g_af);
}

/// K-108（判定 A）：基準の組成の気体，圧力 p_ref の定常のポンプ電流を換算すると，当量比がその気体の当量比と合う．
/// 圧力 200 kPa では，D-18 に書いた値（0.8 を 0.76，1.2 を 1.24 と読む）になり，量論は変わらない．換算の範囲の外と NaN は「無い」．
#[test]
fn k108_e_af03_reference_conversion() {
    let g = RealGas::default();
    let s = AfSensor::new(&g);
    for phi in [0.5, 0.7, 0.9, 1.0, 1.1, 1.2, 1.3, 1.5] {
        let x = s.reference(phi).unwrap();
        let ip = s.pump_current_ss(x, s.p_ref);
        let got = s.phi_from_current(ip).unwrap();
        println!("K-108 φ {phi}：基準の組成 O₂ {:.5}，CO {:.5}，H₂ {:.5}，電流 {:.4} mA，換算 {got:.15}", x[0], x[1], x[2], ip * 1e3);
        judge_a(&format!("K-108 φ {phi}"), got - phi, 256.0, phi);
    }
    let at = |phi: f64, p: f64| s.phi_from_current(s.pump_current_ss(s.reference(phi).unwrap(), p)).unwrap();
    let (lean, rich, stoich) = (at(0.8, 200e3), at(1.2, 200e3), at(1.0, 200e3));
    println!("K-108 200 kPa：0.8 を {lean:.4}，1.2 を {rich:.4}，1.0 を {stoich:.6} と読む");
    assert!((lean - 0.76).abs() < 0.005 && (rich - 1.24).abs() < 0.005, "K-108：200 kPa の読みが D-18 の値（0.76，1.24）と合わない");
    assert_eq!(stoich, 1.0, "K-108：量論の読みが圧力で変わる");
    // 範囲の外
    assert_eq!(s.phi_from_current(f64::NAN), None);
    assert_eq!(s.phi_from_current(f64::INFINITY), None);
    assert_eq!(s.phi_from_current(s.g_af * 0.25), None, "空気より O₂ が多い電流を換算した");
    assert_eq!(s.phi_from_current(-1.0), None, "φ = 2 よりリッチな電流を換算した");
    assert!(s.phi_from_current(s.pump_current_ss(s.reference(2.0).unwrap(), s.p_ref)).is_some_and(|p| (p - 2.0).abs() < 1e-12));
    assert!(s.reference(0.0).is_none() && s.reference(f64::NAN).is_none());
}

/// K-109（判定 B．次数 3）：静止した管（両端を閉じる．希薄の既燃ガス）にセンサを置き，電流の初めの値を 0 にして始めると，
/// I_p(t) が I_ss + (I_p(0) − I_ss) e^{−t/τ_s} に 3 次で収束する．
#[test]
fn k109_e_af02_step_response() {
    let g = RealGas::default();
    let y = burned(&g, 0.8);
    let cfg = AfSensor::new(&g);
    let build = || {
        // セルを長くして，管の CFL の刻みがセンサの時定数より十分長くなるようにする
        let n = 3;
        let mut c = PipeConfig::uniform(air(), n, 30_000.0, 0.05);
        c.real = Some(g.clone());
        let init = vec![Prim { rho: rho_pt(&g, P_ATM, 700.0, &y), u: 0.0, p: P_ATM, y }; n];
        let closed = Link::Fixed(EndConfig::closed());
        let mut s = System::build(SystemParts { pipes: vec![(c, init)], links: vec![[closed, closed]], sensors: vec![SensorProbe { pipe: 0, cell: 1, cfg }], ..Default::default() }).unwrap();
        s.set_sensor_current(0, 0.0);
        s
    };
    let i_ss = build().sensor_state(0).ip_ss;
    assert!(i_ss > 1e-4, "希薄の気体の定常の電流 {i_ss}");
    let exact = i_ss * (1.0 - (-1.0_f64).exp());
    let e: [f64; 3] = [5.0, 10.0, 20.0].map(|k| {
        let mut s = build();
        let dt = cfg.tau_s / k;
        for _ in 0..k as usize {
            let got = s.step_once(dt).unwrap();
            assert!((got - dt).abs() <= 1e-12 * dt, "刻みが管の条件で縮んだ");
        }
        (s.sensor_state(0).ip - exact).abs() / exact
    });
    println!("K-109：定常の電流 {:.5} mA，t = τ_s の厳密な値 {:.5} mA", i_ss * 1e3, exact * 1e3);
    judge_b("K-109 センサの応答", e, 3.0, 1e-13);
}

fn valve(open_deg: f64, lmax: f64, d: f64) -> Valve {
    Valve { theta_o: open_deg.to_radians(), duration: 240f64.to_radians(), lmax, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) }
}

/// 1 気筒（直噴，燃焼あり）と吸排気の管．`sensor` があれば排気の管（管 1）の中央に置く．
fn engine(phi: f64, sensor: Option<AfSensor>) -> System {
    let g = RealGas::default();
    let n = 14;
    let mk = || {
        let mut c = PipeConfig::uniform(air(), n, 0.3, 0.04);
        c.real = Some(g.clone());
        c.reactions = true;
        c
    };
    let init = vec![Prim { rho: rho_pt(&g, P_ATM, 300.0, &Y_AIR), u: 0.0, p: P_ATM, y: Y_AIR }; n];
    let atm = Link::Fixed(EndConfig { psi: 1.0, p0: P_ATM, t0: 300.0, y0: Y_AIR });
    let cyl = CylinderConfig { name: "気筒".into(), geom: Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }, offset: 0.0, intake: valve(350.0, 0.009, 0.033), exhaust: valve(140.0, 0.009, 0.028), combustion: Some(Combustion::default()), wall: Some(CylinderWall::default()), injection: Some(Injection { phi_target: Some(phi), ..Default::default() }) };
    let mut en = Engine::new(3000.0);
    en.theta0 = PI;
    System::build(SystemParts {
        pipes: vec![(mk(), init.clone()), (mk(), init)],
        cylinders: vec![(cyl, CylinderInit { p: P_ATM, t: 300.0, y: Y_AIR, burned: None })],
        links: vec![[atm, Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, atm]],
        engine: Some(en),
        sensors: sensor.map(|cfg| SensorProbe { pipe: 1, cell: n / 2, cfg }).into_iter().collect(),
        ..Default::default()
    })
    .unwrap()
}

fn fingerprint(s: &System) -> String {
    format!("{:?} {:?} {:?} {:?} {:?}", s.totals(), s.cylinder(0).state_now(), s.cylinder(0).last_cycle(), s.pipe(1).prim(3), s.steps())
}

/// K-110：燃焼のある 1 気筒と管の系（2 サイクル）で，センサを置いた計算と置かない計算の，気筒と管の状態がビットまで同じ．
/// センサの側は，サイクルごとの平均の当量比が出て，瞬時の値の範囲の中にある．
#[test]
fn k110_e_af02_sensor_independent() {
    let g = RealGas::default();
    let (a, b) = std::thread::scope(|sc| {
        let t_end = 2.0 * CYCLE / OMEGA;
        let h = sc.spawn(move || {
            let mut s = engine(1.1, None);
            while s.time() < t_end - 1e-12 {
                s.step_once(t_end - s.time()).unwrap();
            }
            fingerprint(&s)
        });
        let mut s = engine(1.1, Some(AfSensor::new(&g)));
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        while s.time() < t_end - 1e-12 {
            s.step_once(t_end - s.time()).unwrap();
            if s.time() > CYCLE / OMEGA {
                if let Some(p) = s.sensor_state(0).phi_s {
                    lo = lo.min(p);
                    hi = hi.max(p);
                }
            }
        }
        let rec: Vec<_> = s.sensor_series(0).copied().collect();
        println!("K-110 センサ：サイクルの平均の当量比 {:?}，2 サイクル目の瞬時の値 {lo:.4}〜{hi:.4}", rec.iter().map(|r| r.phi_mean).collect::<Vec<_>>());
        assert_eq!(rec.len(), 2, "サイクルの記録の数");
        if let Some(m) = rec[1].phi_mean {
            assert!(m >= lo - 1e-9 && m <= hi + 1e-9, "平均が瞬時の値の範囲の外");
        }
        (h.join().unwrap(), fingerprint(&s))
    });
    assert_eq!(a, b, "K-110：センサを置くと機関の計算が変わる");
}

/// 換算の範囲と平均（S-18 のテスト 5，手順 7）：運転の途中でセンサの電流を範囲の外（φ = 2 よりリッチ）に置くと，その時間を含むサイクルの平均の当量比が「無い」になり，
/// 範囲に戻った後のサイクルではまた値が出る（瞬時に換算した値の時間の平均．「無い」時間があれば平均も「無い」）．
#[test]
fn k108_e_af03_cycle_mean_with_gaps() {
    let g = RealGas::default();
    let cfg = AfSensor::new(&g);
    let air = cfg.pump_current_ss(mole_fractions(&g, 300.0, rho_pt(&g, P_ATM, 300.0, &Y_AIR), &Y_AIR, &mut Warm::default()).unwrap(), P_ATM);
    println!("空気の電流 {:.5} mA，換算 {:?}", air * 1e3, cfg.phi_from_current(air));
    let mut s = engine(1.0, Some(cfg));
    // 初めの管は空気で，センサの位置の圧力が基準の圧力より少しでも高いと，空気の電流は φ = 0 の値より大きく（E-AF01 の f_p），範囲の外になる．量論の電流から始める
    s.set_sensor_current(0, 0.0);
    s.step(CYCLE / OMEGA).unwrap();
    // φ = 2 の電流より少しリッチ（範囲の外）
    let rich = 1.1 * cfg.pump_current_ss(cfg.reference(2.0).unwrap(), cfg.p_ref);
    s.set_sensor_current(0, rich);
    assert_eq!(s.sensor_state(0).phi_s, None, "範囲の外の電流を換算した");
    for _ in 0..2 {
        s.step(CYCLE / OMEGA).unwrap();
    }
    let rec: Vec<_> = s.sensor_series(0).copied().collect();
    println!("換算の範囲と平均：{rec:?}");
    assert_eq!(rec.len(), 3);
    assert!(rec[0].phi_mean.is_some(), "初めのサイクルの平均が無い");
    assert!(rec[1].phi_mean.is_none(), "範囲の外の時間を含むサイクルに平均がある");
    assert!(rec[2].phi_mean.is_some(), "範囲に戻った後のサイクルの平均が無い");
    assert!(rec.iter().all(|r| r.ip_mean.is_finite()));
}


/// 4 気筒（3000 rpm，直噴，ノックの制御あり，回転数は一定）で，排気管の合流部の出口から `dist` [m] にセンサを置いた系．
fn inline4(phi: f64, dist: f64) -> System {
    use hi4_core::{Dynamics, Dyno, IgnitionControl, Inline4};
    let comb = Combustion { control: Some(IgnitionControl::default()), ..Default::default() };
    let c = CylinderConfig { name: "気筒".into(), geom: Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }, offset: 0.0, intake: valve(350.0, 0.009, 0.033), exhaust: valve(140.0, 0.009, 0.028), combustion: Some(comb), wall: Some(CylinderWall::default()), injection: Some(Injection { phi_target: Some(phi), ..Default::default() }) };
    let g = RealGas::default();
    let mut e = Inline4::new(c, Y_AIR, Some(g.clone()));
    e.reactions = true;
    e.rpm = 3000.0;
    e.dynamics = Some(Dynamics::new(Dyno::Fixed));
    e.sensor = Some((dist, AfSensor::new(&g)));
    e.build().unwrap()
}

/// 1 サイクルを進め，その間のセンサの瞬時の換算の最小と最大（「無い」時間の割合）を返す．
fn cycle_scan(s: &mut System) -> (f64, f64, f64) {
    let t_end = s.time() + CYCLE / OMEGA;
    let (mut lo, mut hi, mut none, mut tot) = (f64::INFINITY, f64::NEG_INFINITY, 0.0, 0.0);
    while s.time() < t_end - 1e-12 {
        let t0 = s.time();
        s.step_once(t_end - t0).unwrap();
        let dt = s.time() - t0;
        tot += dt;
        match s.sensor_state(0).phi_s {
            Some(p) => {
                lo = lo.min(p);
                hi = hi.max(p);
            }
            None => none += dt,
        }
    }
    (lo, hi, none / tot)
}

/// 測ること（S-18 の 1〜3．予測として記録．判定しない）：4 気筒（3000 rpm，直噴）の当量比の設定 0.8，1.0，1.2 での φ_s の 1 サイクルの最小と最大，平均 φ̄_s，
/// 筒内の当量比との差．階段状の変化（1.0 → 1.1）で φ̄_s が変化の 63 % に達するサイクルの数．センサの位置（0.1 m と 0.8 m）の違い．
#[test]
#[ignore]
fn measure_sensor() {
    const N: usize = 12;
    let cases: Vec<(f64, f64, bool)> = vec![(0.8, 0.1, false), (1.0, 0.1, false), (1.2, 0.1, false), (1.0, 0.8, false), (1.0, 0.1, true), (1.0, 0.8, true)];
    std::thread::scope(|sc| {
        let hs: Vec<_> = cases
            .into_iter()
            .map(|(phi, dist, stepped)| {
                sc.spawn(move || {
                    let t0 = std::time::Instant::now();
                    let mut s = inline4(phi, dist);
                    let mut out = String::new();
                    if !stepped {
                        for _ in 0..N - 1 {
                            s.step(CYCLE / OMEGA).unwrap();
                        }
                        let (lo, hi, none) = cycle_scan(&mut s);
                        let rec = s.sensor_series(0).last().copied().unwrap();
                        let phi_c: Vec<f64> = (0..4).filter_map(|k| s.cylinder(k).last_cycle().map(|r| r.phi_c)).collect();
                        let phi_ex: Vec<f64> = (0..4).filter_map(|k| s.cylinder(k).last_cycle().map(|r| r.phi_ex)).collect();
                        let mean_c = phi_c.iter().sum::<f64>() / phi_c.len() as f64;
                        let st = s.sensor_state(0);
                        out += &format!(
                            "φ 設定 {phi}，位置 {dist} m：{N} サイクル目の φ_s {lo:.4}〜{hi:.4}（無い時間 {:.1} %），φ̄_s {:?}，φ(Ī_p) {:?}，筒内 φ_c [{}]（平均 {mean_c:.4}，差 {:+.4}），排気 φ_ex [{}]，終わりの x [{:.5} {:.5} {:.5}]，p {:.1} kPa",
                            none * 100.0,
                            rec.phi_mean.map(|x| (x * 1e4).round() / 1e4),
                            AfSensor::new(&RealGas::default()).phi_from_current(rec.ip_mean).map(|x| (x * 1e4).round() / 1e4),
                            phi_c.iter().map(|x| format!("{x:.4}")).collect::<Vec<_>>().join(" "),
                            rec.phi_mean.unwrap_or(f64::NAN) - mean_c,
                            phi_ex.iter().map(|x| format!("{x:.4}")).collect::<Vec<_>>().join(" "),
                            st.x[0],
                            st.x[1],
                            st.x[2],
                            st.p / 1e3
                        );
                    } else {
                        for _ in 0..N {
                            s.step(CYCLE / OMEGA).unwrap();
                        }
                        let before = s.sensor_series(0).last().and_then(|r| r.phi_mean).unwrap_or(f64::NAN);
                        for k in 0..4 {
                            s.cylinder_mut(k).cfg.injection.as_mut().unwrap().phi_target = Some(1.1);
                        }
                        let mut seq = vec![];
                        for _ in 0..N {
                            s.step(CYCLE / OMEGA).unwrap();
                            seq.push(s.sensor_series(0).last().and_then(|r| r.phi_mean).unwrap_or(f64::NAN));
                        }
                        let after = *seq.last().unwrap();
                        let n63 = seq.iter().position(|&x| (x - before) >= 0.63 * (after - before)).map(|i| i + 1);
                        out += &format!(
                            "階段 1.0 → 1.1，位置 {dist} m：前 φ̄_s {before:.4}，後の列 [{}]，63 % に達するサイクル {n63:?}（変えたサイクルを 1）",
                            seq.iter().map(|x| format!("{x:.4}")).collect::<Vec<_>>().join(" ")
                        );
                    }
                    format!("{out}（{:.0} s）", t0.elapsed().as_secs_f64())
                })
            })
            .collect();
        for h in hs {
            println!("{}", h.join().unwrap());
        }
    });
}

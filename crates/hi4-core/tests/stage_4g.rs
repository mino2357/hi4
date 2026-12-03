//! 段階 4g の物理テスト（S-19：気筒別の燃料噴射の制御）．関数の名前は確かめることの番号（K-nn）で始める．

mod common;
use common::*;
use hi4_core::sensor::mole_fractions;
use hi4_core::thermo::{RealGas, Warm};
use hi4_core::{AfSensor, CamPhase, Combustion, CylinderConfig, CylinderInit, CylinderWall, EndConfig, Engine, FuelControl, Geometry, Injection, Link, PipeConfig, Prim, SensorProbe, System, SystemParts, Valve, VolumeConfig, VolumeInit, NY, Y_AIR};
use std::f64::consts::PI;

const CYCLE: f64 = 4.0 * PI;
const OMEGA: f64 = 3000.0 * PI / 30.0;
const P_ATM: f64 = 101_325.0;
/// 管の中の反応（再結合）は切る．制御の試験で判定に関わらず，普段の verify の時間に入れるため（反応の検査は S-03 の試験）．
const REACT: bool = false;

/// 判定 C：値の大きさが許す幅 `tol` 以下．
fn judge_c(name: &str, v: f64, tol: f64) {
    println!("{name}: {v:+.3e}（幅 {tol:.1e}）");
    assert!(v.abs() <= tol, "{name}：{v} が幅 {tol} の外");
}

fn rho_pt(g: &RealGas, p: f64, t: f64, y: &[f64; NY]) -> f64 {
    let mut w = Warm::default();
    let mut rho = p / (g.r_air() * t);
    for _ in 0..60 {
        rho = p / (g.props(t, rho, y, &mut w).unwrap().r * t);
    }
    rho
}

fn valve(open_deg: f64, lmax: f64, d: f64) -> Valve {
    Valve { theta_o: open_deg.to_radians(), duration: 240f64.to_radians(), lmax, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) }
}

fn cyl(name: &str, offset: f64, phi: f64) -> CylinderConfig {
    CylinderConfig { name: name.into(), geom: Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }, offset, intake: valve(350.0, 0.009, 0.033), exhaust: valve(140.0, 0.009, 0.028), combustion: Some(Combustion::default()), wall: Some(CylinderWall::default()), injection: Some(Injection { phi_target: Some(phi), ..Default::default() }) }
}

fn pipe(g: &RealGas, len: f64, n: usize) -> (PipeConfig, Vec<Prim>) {
    let mut c = PipeConfig::uniform(air(), n, len, 0.025);
    c.real = Some(g.clone());
    c.reactions = REACT;
    (c, vec![Prim { rho: rho_pt(g, P_ATM, 300.0, &Y_AIR), u: 0.0, p: P_ATM, y: Y_AIR }; n])
}

fn atm_end() -> EndConfig {
    EndConfig { psi: 1.0, p0: P_ATM, t0: 300.0, y0: Y_AIR }
}

fn atm() -> Link {
    Link::Fixed(atm_end())
}

/// K-113 の系の排気管の出口の開口の比（ψ 0.5 で φ̄_s ≈ 1.003，共通の補正 ≈ +0.007．ψ 0.7 では大気の混入が残り，
/// 11 サイクル目の d_n が幅を外れた．ψ 1 では φ̄_s 0.758 で共通の補正が上限 +0.25 に張り付く．測った．2026-12-03）
const PSI_TAIL: f64 = 0.5;

/// 試験の機関（3000 rpm）．制御の試験なので，クランク角の刻みの上限を 1° にして速くする（管の CFL の条件はそのまま）．
fn engine() -> Engine {
    let mut en = Engine::new(3000.0);
    en.theta0 = PI;
    en.dtheta_max = 1f64.to_radians();
    en
}

/// 1 気筒（直噴 φ 1）と吸排気の管．センサは排気の管の弁の近く（セル 2）．
fn single(sensor: Option<AfSensor>, fuel: Option<FuelControl>) -> System {
    let g = RealGas::default();
    System::build(SystemParts {
        pipes: vec![pipe(&g, 0.3, 7), pipe(&g, 0.3, 7)],
        cylinders: vec![(cyl("気筒", 0.0, 1.0), CylinderInit { p: P_ATM, t: 300.0, y: Y_AIR, burned: None })],
        links: vec![[atm(), Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, atm()]],
        engine: Some(engine()),
        sensors: sensor.map(|cfg| SensorProbe { pipe: 1, cell: 1, cfg }).into_iter().collect(),
        fuel,
        ..Default::default()
    })
    .unwrap()
}

/// 2 気筒（点火の間隔 2π）．排気の枝管が容積（1 L）にまとまり，1 本の排気管につながる．センサは容積の出口の近く（セル 1）．
/// 普段の verify の時間に入れるため，合流部（S-06）でなく容積でまとめる（どの気筒の排気も同じ 1 か所のセンサを通るのは同じ）．
/// 排気管の大気の端は開口の比 `PSI_TAIL` で絞る（消音器の代わり）．絞らないと，排気の脈動の負圧で大気が排気管を逆流してセンサまで届き，
/// 排気弁を出た気体が φ 1.25 でもセンサは φ̄_s 0.758 と読んで，共通の補正が上限に張り付く（測った．2026-12-03）．
fn twin(sensor: AfSensor, fuel: FuelControl) -> System {
    let g = RealGas::default();
    let init = || CylinderInit { p: P_ATM, t: 300.0, y: Y_AIR, burned: None };
    System::build(SystemParts {
        pipes: vec![pipe(&g, 0.3, 7), pipe(&g, 0.3, 7), pipe(&g, 0.2, 5), pipe(&g, 0.2, 5), pipe(&g, 0.4, 10)],
        cylinders: vec![(cyl("気筒 1", 0.0, 1.0), init()), (cyl("気筒 2", 2.0 * PI, 1.0), init())],
        volumes: vec![(VolumeConfig { name: "排気の集合部".into(), volume: 1.0e-3, wall: None }, VolumeInit { p: P_ATM, t: 300.0, y: Y_AIR })],
        links: vec![
            [atm(), Link::Cylinder { index: 0, intake: true }],
            [atm(), Link::Cylinder { index: 1, intake: true }],
            [Link::Cylinder { index: 0, intake: false }, Link::Volume { index: 0, psi: 1.0 }],
            [Link::Cylinder { index: 1, intake: false }, Link::Volume { index: 0, psi: 1.0 }],
            [Link::Volume { index: 0, psi: 1.0 }, Link::Fixed(EndConfig { psi: PSI_TAIL, ..atm_end() })],
        ],
        engine: Some(engine()),
        sensors: vec![SensorProbe { pipe: 4, cell: 1, cfg: sensor }],
        fuel: Some(fuel),
        ..Default::default()
    })
    .unwrap()
}

fn fingerprint(s: &System) -> String {
    format!("{:?} {:?} {:?} {:?} {:?}", s.totals(), s.cylinder(0).state_now(), s.cylinder(0).last_cycle(), s.pipe(1).prim(3), s.steps())
}

/// K-111（判定 A）：燃料の制御を置き，補正を両方切り，ばらつきを 1 にすると，噴射量が指令の値とちょうど同じで，制御を置かない系とビットまで同じ．
#[test]
fn k111_e_n04_e_n07_off_is_identity() {
    let g = RealGas::default();
    let (a, b) = std::thread::scope(|sc| {
        let h = sc.spawn(|| {
            let mut s = single(Some(AfSensor::new(&RealGas::default())), None);
            let t_end = 2.0 * CYCLE / OMEGA;
            while s.time() < t_end - 1e-12 {
                s.step_once(t_end - s.time()).unwrap();
            }
            fingerprint(&s)
        });
        let mut s = single(Some(AfSensor::new(&g)), Some(FuelControl { g: vec![1.0], ..Default::default() }));
        let mut seen = 0;
        let t_end = 2.0 * CYCLE / OMEGA;
        let mut last = (f64::NAN, f64::NAN);
        while s.time() < t_end - 1e-12 {
            s.step_once(t_end - s.time()).unwrap();
            let cmd = s.cylinder(0).injection_command();
            if cmd != last && cmd.0 > 0.0 {
                assert_eq!(cmd.1, cmd.0, "K-111：補正を切ったのに噴射量が指令と違う");
                seen += 1;
                last = cmd;
            }
        }
        println!("K-111：噴射 {seen} 回，最後の指令 {:.6e} kg，記録 {:?}", last.0, s.fuel_series().map(|r| (r.c_com, r.held_com)).collect::<Vec<_>>());
        assert!(seen >= 2, "噴射を見ていない");
        (h.join().unwrap(), fingerprint(&s))
    });
    assert_eq!(a, b, "K-111：補正を切った燃料の制御を置くと，計算が変わる");
}

/// K-112（判定 C）：1 気筒で噴射弁のばらつき 1.1，共通の補正だけを入れる．周期定常の φ̄_s が目標 ± δφ に入る．
/// 途中で 1 サイクルだけセンサの電流を範囲の外に置くと，そのサイクルの補正は変わらず（止めた印），次のサイクルから積み直して同じ幅に戻る．
#[test]
fn k112_e_n05_common_correction() {
    const DPHI: f64 = 0.002;
    let g = RealGas::default();
    let sensor = AfSensor { tau_s: 2e-3, ..AfSensor::new(&g) };
    let fuel = FuelControl { common: true, k_c: 0.3, g: vec![1.1], ..Default::default() };
    let mut s = single(Some(sensor), Some(fuel));
    let (n1, n2) = (17, 4);
    for _ in 0..n1 {
        s.step(CYCLE / OMEGA).unwrap();
    }
    let rich = 1.1 * sensor.pump_current_ss(sensor.reference(2.0).unwrap(), sensor.p_ref);
    let c_before = s.fuel_corrections().unwrap().0;
    s.set_sensor_current(0, rich);
    for _ in 0..n2 {
        s.step(CYCLE / OMEGA).unwrap();
    }
    let rec: Vec<_> = s.fuel_series().cloned().collect();
    for (k, r) in rec.iter().enumerate() {
        println!("K-112 サイクル {}：φ̄_s {:?}，c_com {:+.5}，止めた {}（続けて {}）", k + 1, r.phi_s.map(|x| (x * 1e5).round() / 1e5), r.c_com, r.held_com, r.run_com);
    }
    let held = &rec[n1];
    assert!(held.held_com && held.phi_s.is_none() && held.run_com == 1, "K-112：範囲の外のサイクルで補正を止めていない");
    assert_eq!(held.c_com, c_before, "K-112：止めたサイクルで補正が変わった");
    assert!(!rec[n1 + 1].held_com && rec[n1 + 1].run_com == 0, "K-112：値が戻った次のサイクルで積み直していない");
    for r in [&rec[n1 - 3..n1], &rec[rec.len() - 3..]].concat() {
        let p = r.phi_s.expect("周期定常の φ̄_s");
        judge_c("K-112 φ̄_s − φ_t", p - r.phi_t, DPHI);
    }
}

/// K-113（判定 C）：2 気筒，ばらつき [1.05，0.95]，両方の補正を入れる．周期定常で，どの気筒でもずれの推定が ±δφ に入る．
/// 補正の後の気筒ごとの当量比を記録する（判定しない．補正の前と後の比べは 4 気筒の `long_` の試験で記録する．普段の verify の時間に入れるため）．
#[test]
fn k113_e_n06_e_n08_per_cylinder_correction() {
    const DPHI: f64 = 0.002;
    let g = RealGas::default();
    let sensor = AfSensor { tau_s: 2e-3, ..AfSensor::new(&g) };
    // 推定のずれは，集合部と管の中で混ざって実際の差より小さく出る．遅れによる振動を起こさずに速く収めるゲイン
    // θ_del は，0°，90°，180°，270° を試して最も速く収まった 90°（この系の値．4 気筒の標準の系の値とは違う）
    let fuel = FuelControl { common: true, per_cyl: true, k_c: 0.25, k_cyl: 1.0, theta_del: 90f64.to_radians(), g: vec![1.05, 0.95], ..Default::default() };
    let mut s = twin(sensor, fuel);
    // d_n が幅に入るのは 11 サイクル目から（測った）．最後の 3 サイクル（11〜13）で判定する
    for _ in 0..11 {
        s.step(CYCLE / OMEGA).unwrap();
    }
    // 最後の 2 サイクルは，ステップの終わりごとの (θ, φ_s) を記録する（E-N06 の定義どおりかを，テストの側で積み直して確かめる）
    let mut trace = vec![(s.theta(), s.sensor_state(0).phi_s.unwrap_or(f64::NAN))];
    let t_end = s.time() + 2.0 * CYCLE / OMEGA;
    while s.time() < t_end - 1e-12 {
        s.step_once(t_end - s.time()).unwrap();
        trace.push((s.theta(), s.sensor_state(0).phi_s.unwrap_or(f64::NAN)));
    }
    for r in s.fuel_series() {
        println!("K-113：φ̄_s {:?}，c_com {:+.5}，c {:?}，d {:?}，止めた {}", r.phi_s.map(|x| (x * 1e5).round() / 1e5), r.c_com, r.c.iter().map(|x| (x * 1e5).round() / 1e5).collect::<Vec<_>>(), r.d.as_ref().map(|d| d.iter().map(|x| (x * 1e5).round() / 1e5).collect::<Vec<_>>()), r.held_cyl);
    }
    println!("K-113：補正の後の気筒ごとの当量比（筒内）{:?}", (0..2).map(|k| s.cylinder(k).last_cycle().map(|r| r.phi_c).unwrap_or(f64::NAN)).collect::<Vec<_>>());
    let rec: Vec<_> = s.fuel_series().cloned().collect();
    for r in &rec[rec.len() - 3..] {
        // 試験の条件：共通の補正が上限と下限に張り付いていない（センサが排気を読んでいる正常の域で，気筒ごとの補正を確かめる）
        assert!(r.c_com.abs() < 0.5 * FuelControl::default().c_max, "K-113 の試験の条件：共通の補正 {:+.4} が範囲の端に近い", r.c_com);
        let d = r.d.as_ref().expect("周期定常のずれの推定");
        for (k, &x) in d.iter().enumerate() {
            judge_c(&format!("K-113 気筒 {} の d_n", k + 1), x, DPHI);
        }
    }
    // E-N06 の定義どおり：最後の区切りの前に終わった各気筒の窓 [θ_EVO + θ_del + Δ_n, +π] で，記録した φ_s を台形で積んだ平均の差が，記録の d_n と合う
    let b_last = trace.last().unwrap().0;
    let means: Vec<f64> = (0..2)
        .map(|k| {
            let start0 = 140f64.to_radians() + 90f64.to_radians() + s.cylinder(k).cfg.offset;
            // 終わりが (b_last − 4π, b_last] に入る窓
            let m = ((b_last - (start0 + PI)) / CYCLE).floor();
            let (a, e) = (start0 + m * CYCLE, start0 + m * CYCLE + PI);
            let tol = 1e-6;
            let sum: f64 = trace.windows(2).filter(|w| w[0].0 >= a - tol && w[1].0 <= e + tol).map(|w| 0.5 * (w[0].1 + w[1].1) * (w[1].0 - w[0].0)).sum();
            sum / PI
        })
        .collect();
    let avg = 0.5 * (means[0] + means[1]);
    let d_rec = rec.last().unwrap().d.clone().expect("d");
    for k in 0..2 {
        println!("K-113 E-N06：気筒 {} の d，記録 {:+.6e}，テストの側で積んだ値 {:+.6e}", k + 1, d_rec[k], means[k] - avg);
        assert!((d_rec[k] - (means[k] - avg)).abs() <= 1e-6, "K-113：記録の d_n が E-N06 の定義（窓の φ_s の平均の差）と合わない");
    }
}

/// 補正の窓口（S-19 のテストの 4）：不正な設定は誤り．
#[test]
fn k113_fuel_control_config() {
    let g = RealGas::default();
    let ok = |f: FuelControl| {
        System::build(SystemParts {
            pipes: vec![pipe(&g, 0.3, 7), pipe(&g, 0.3, 7)],
            cylinders: vec![(cyl("気筒", 0.0, 1.0), CylinderInit { p: P_ATM, t: 300.0, y: Y_AIR, burned: None })],
            links: vec![[atm(), Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, atm()]],
            engine: Some(engine()),
            sensors: vec![SensorProbe { pipe: 1, cell: 2, cfg: AfSensor::new(&g) }],
            fuel: Some(f),
            ..Default::default()
        })
        .is_ok()
    };
    let d = FuelControl { common: true, per_cyl: true, ..Default::default() };
    assert!(ok(d.clone()));
    for bad in [
        FuelControl { k_c: -0.1, ..d.clone() },
        FuelControl { k_cyl: f64::NAN, ..d.clone() },
        FuelControl { c_max: 0.0, ..d.clone() },
        FuelControl { theta_del: f64::INFINITY, ..d.clone() },
        FuelControl { g: vec![0.0], ..d.clone() },
        FuelControl { g: vec![1.0, 1.0], ..d.clone() },
        FuelControl { sensor: 1, ..d.clone() },
    ] {
        assert!(!ok(bad.clone()), "設定の誤りを通した：{bad:?}");
    }
    // 目標の無い気筒
    let mut c = cyl("気筒", 0.0, 1.0);
    c.injection = Some(Injection::default());
    let r = System::build(SystemParts {
        pipes: vec![pipe(&g, 0.3, 7), pipe(&g, 0.3, 7)],
        cylinders: vec![(c, CylinderInit { p: P_ATM, t: 300.0, y: Y_AIR, burned: None })],
        links: vec![[atm(), Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, atm()]],
        engine: Some(engine()),
        sensors: vec![SensorProbe { pipe: 1, cell: 2, cfg: AfSensor::new(&g) }],
        fuel: Some(d),
        ..Default::default()
    });
    assert!(r.is_err(), "目標の無い気筒で補正を通した");
}

/// 決めごと 2（S-19 のテストの 5）：モデルの空気（300 K）の電流を換算すると φ_s = 0（丸め）で，「無い」にならない．
#[test]
fn k108_e_af03_air_reads_zero() {
    let g = RealGas::default();
    let s = AfSensor::new(&g);
    for (t, p) in [(300.0, P_ATM), (800.0, 200e3)] {
        let x = mole_fractions(&g, t, rho_pt(&g, p, t, &Y_AIR), &Y_AIR, &mut Warm::default()).unwrap();
        let phi = s.phi_from_current(s.pump_current_ss(x, s.p_ref)).expect("空気が「無い」になった");
        println!("空気 {t} K：O₂ のモル分率 {:.9}（1/4.76 = {:.9}），換算 {phi:.3e}", x[0], 1.0 / 4.76);
        assert!(phi.abs() <= 1e-12, "空気の換算 {phi}");
    }
}



/// 4 気筒（3000 rpm，直噴，ノックの制御あり，回転数は一定）．センサは排気管の合流部の出口から 0.1 m．
fn inline4(phi: f64, sensor: AfSensor, fuel: FuelControl, intake_phase: f64) -> System {
    use hi4_core::{Dynamics, Dyno, IgnitionControl, Inline4};
    let comb = Combustion { control: Some(IgnitionControl::default()), ..Default::default() };
    let mut c = cyl("気筒", 0.0, phi);
    c.combustion = Some(comb);
    c.intake.phase = CamPhase::Fixed(intake_phase);
    let mut e = Inline4::new(c, Y_AIR, Some(RealGas::default()));
    e.reactions = true;
    e.rpm = 3000.0;
    e.dynamics = Some(Dynamics::new(Dyno::Fixed));
    e.sensor = Some((0.1, sensor));
    e.fuel = Some(fuel);
    e.build().unwrap()
}

/// 測ること（S-19 の 1〜4．予測として記録．判定しない）．
#[test]
#[ignore]
fn measure_fuel() {
    const N: usize = 30;
    let g4 = vec![1.05, 1.0, 1.0, 0.95];
    let mut cases: Vec<(String, f64, f64, FuelControl, f64)> = vec![];
    for tau in [0.05, 0.005] {
        for del in [0.0, 90.0, 180.0, 270.0] {
            cases.push((format!("τ_s {} ms，θ_del {del}°", tau * 1e3), 1.0, tau, FuelControl { common: true, per_cyl: true, k_cyl: 1.0, theta_del: f64::to_radians(del), g: g4.clone(), ..Default::default() }, 0.0));
        }
    }
    cases.push(("吸気のカムを 40° 進める（重なり 40° 増し），共通だけ".into(), 1.0, 0.05, FuelControl { common: true, estimate: true, ..Default::default() }, -40f64.to_radians()));
    cases.push(("φ_t 1.2，共通だけ，ばらつき無し".into(), 1.2, 0.05, FuelControl { common: true, ..Default::default() }, 0.0));
    let only = std::env::var("HI4_CASE").ok();
    std::thread::scope(|sc| {
        let hs: Vec<_> = cases
            .into_iter()
            .filter(|c| only.as_deref().is_none_or(|o| c.0.contains(o)))
            .map(|(name, phi, tau, fuel, ph)| {
                sc.spawn(move || {
                    let t0 = std::time::Instant::now();
                    let sensor = AfSensor { tau_s: tau, ..AfSensor::new(&RealGas::default()) };
                    let mut s = inline4(phi, sensor, fuel, ph);
                    let mut err = String::new();
                    for _ in 0..N {
                        if let Err(e) = s.step(CYCLE / OMEGA) {
                            err = format!("，止まった {e:?}");
                            break;
                        }
                    }
                    let rec: Vec<_> = s.fuel_series().cloned().collect();
                    let first = rec.iter().position(|r| r.phi_s.is_some()).map(|i| i + 1);
                    let held = rec.iter().filter(|r| r.held_com || r.held_cyl).count();
                    let d = |r: &hi4_core::FuelRecord| r.d.as_ref().map(|d| d.iter().map(|x| x.abs()).fold(0.0, f64::max));
                    let dmax: Vec<String> = rec.iter().map(|r| d(r).map(|x| format!("{x:.4}")).unwrap_or("-".into())).collect();
                    let conv = rec.iter().rposition(|r| d(r).is_none_or(|x| x > 0.002)).map(|i| i + 2);
                    let phi_c: Vec<f64> = (0..4).filter_map(|k| s.cylinder(k).last_cycle().map(|r| r.phi_c)).collect();
                    let last = rec.last().unwrap();
                    format!(
                        "{name}{err}：初めて φ̄_s が出たサイクル {first:?}，止めたサイクル {held}／{}，c_com {:+.4}，c [{}]，最後の φ̄_s {:?}，筒内 φ_c [{}]，max|d| の列 [{}]，max|d| ≤ 0.002 が続く初めのサイクル {conv:?}（{:.0} s）",
                        rec.len(),
                        last.c_com,
                        last.c.iter().map(|x| format!("{x:+.4}")).collect::<Vec<_>>().join(" "),
                        last.phi_s.map(|x| (x * 1e4).round() / 1e4),
                        phi_c.iter().map(|x| format!("{x:.4}")).collect::<Vec<_>>().join(" "),
                        dmax.join(" "),
                        t0.elapsed().as_secs_f64()
                    )
                })
            })
            .collect();
        for h in hs {
            println!("{}", h.join().unwrap());
        }
    });
}

/// 測ること 2 の材料（予測として記録．判定しない）：4 気筒で 1 気筒だけ噴射量を 5 % 増やした周期定常の，1 サイクルのセンサの φ_s をクランク角に沿って書き出す（基準はばらつき無し）．
/// 書き出した波形から，どの θ_del でも窓の平均とずれの推定の応答を後で計算できる．
#[test]
#[ignore]
fn measure_fuel_response() {
    const N: usize = 20;
    let dir = std::env::var("HI4_OUT").unwrap_or_else(|_| ".".into());
    let cases: Vec<(f64, Vec<f64>)> = vec![(0.05, vec![1.0; 4]), (0.05, vec![1.05, 1.0, 1.0, 1.0]), (0.005, vec![1.0; 4]), (0.005, vec![1.05, 1.0, 1.0, 1.0])];
    std::thread::scope(|sc| {
        for (tau, g) in cases {
            let dir = dir.clone();
            sc.spawn(move || {
                let sensor = AfSensor { tau_s: tau, ..AfSensor::new(&RealGas::default()) };
                let mut s = inline4(1.0, sensor, FuelControl { g: g.clone(), ..Default::default() }, 0.0);
                for _ in 0..N {
                    s.step(CYCLE / OMEGA).unwrap();
                }
                let mut out = format!("# tau_s {tau} g {g:?} offsets {:?}\n", (0..4).map(|k| s.cylinder(k).cfg.offset).collect::<Vec<_>>());
                let t_end = s.time() + CYCLE / OMEGA;
                while s.time() < t_end - 1e-12 {
                    s.step_once(t_end - s.time()).unwrap();
                    out += &format!("{:.9} {:.12}\n", s.theta(), s.sensor_state(0).phi_s.unwrap_or(f64::NAN));
                }
                let name = format!("{dir}/resp_tau{}_g{}.txt", (tau * 1e3) as u32, if g[0] > 1.0 { 1 } else { 0 });
                std::fs::write(&name, out).unwrap();
                println!("書いた {name}");
            });
        }
    });
}

/// K-112 の重い条件（`npm run verify:long`）：4 気筒の標準の系，既定のセンサ（τ_s 50 ms）と既定のゲイン，すべての噴射弁のばらつき 1.1．
#[test]
fn long_k112_e_n05_common_inline4() {
    const DPHI: f64 = 0.002;
    let mut s = inline4(1.0, AfSensor::new(&RealGas::default()), FuelControl { common: true, g: vec![1.1; 4], ..Default::default() }, 0.0);
    // 31 サイクル目から幅に入る（45 サイクルで測った）．余裕を見て 36
    for _ in 0..36 {
        s.step(CYCLE / OMEGA).unwrap();
    }
    let rec: Vec<_> = s.fuel_series().cloned().collect();
    println!("long K-112：φ̄_s [{}]，c_com {:+.5}", rec.iter().map(|r| r.phi_s.map(|x| format!("{x:.4}")).unwrap_or("-".into())).collect::<Vec<_>>().join(" "), rec.last().unwrap().c_com);
    for r in &rec[rec.len() - 3..] {
        judge_c("long K-112 φ̄_s − φ_t", r.phi_s.expect("φ̄_s") - r.phi_t, DPHI);
    }
}

/// K-113 の重い条件（`npm run verify:long`）：4 気筒の標準の系，ばらつき [1.05，1，1，0.95]，両方の補正．
/// 既定のセンサ（τ_s 50 ms）では推定のずれが実際の差の 1 割ほどにしか出ず，収まるのに 100 サイクルを超える（測ること 2）ので，τ_s 5 ms，θ_del 120°，k_cyl 0.6 で確かめる．
#[test]
fn long_k113_e_n06_e_n08_inline4() {
    const DPHI: f64 = 0.002;
    let sensor = AfSensor { tau_s: 5e-3, ..AfSensor::new(&RealGas::default()) };
    let base = FuelControl { common: true, k_cyl: 0.6, theta_del: 120f64.to_radians(), g: vec![1.05, 1.0, 1.0, 0.95], ..Default::default() };
    // max|d| ≤ 0.002 が 17 サイクル目から続く（45 サイクルで測った）．余裕を見て 25
    let n = 25;
    let (before, after) = std::thread::scope(|sc| {
        let h = sc.spawn(|| {
            let mut s = inline4(1.0, sensor, FuelControl { estimate: true, ..base.clone() }, 0.0);
            for _ in 0..n {
                s.step(CYCLE / OMEGA).unwrap();
            }
            s
        });
        let mut s = inline4(1.0, sensor, FuelControl { per_cyl: true, ..base.clone() }, 0.0);
        for _ in 0..n {
            s.step(CYCLE / OMEGA).unwrap();
        }
        (h.join().unwrap(), s)
    });
    let phi_c = |s: &System| (0..4).map(|k| s.cylinder(k).last_cycle().map(|r| r.phi_c).unwrap_or(f64::NAN)).collect::<Vec<_>>();
    let rec: Vec<_> = after.fuel_series().cloned().collect();
    let dmax = |r: &hi4_core::FuelRecord| r.d.as_ref().map(|d| d.iter().map(|x| x.abs()).fold(0.0, f64::max));
    println!("long K-113：max|d| [{}]，c {:?}", rec.iter().map(|r| dmax(r).map(|x| format!("{x:.4}")).unwrap_or("-".into())).collect::<Vec<_>>().join(" "), rec.last().unwrap().c);
    println!("long K-113：気筒ごとの当量比（筒内）補正の前 {:.4?}，後 {:.4?}", phi_c(&before), phi_c(&after));
    for r in &rec[rec.len() - 3..] {
        for (k, &x) in r.d.as_ref().expect("d").iter().enumerate() {
            judge_c(&format!("long K-113 気筒 {} の d_n", k + 1), x, DPHI);
        }
    }
}



/// 上下限（S-19 のテストの 4．E-N05，E-N08）：同じ向きの誤差を続けて与えて上限に張り付かせた後，誤差の向きを逆にすると，次の 1 回の更新で上限から離れる．
/// 切った値を状態にしているので，張り付いた間に内側で積み過ぎていない（出力だけを切る形なら，積み過ぎた分を戻すのに何十回もかかる）．
#[test]
fn k113_e_n08_e_n05_anti_windup() {
    use hi4_core::fuel::{common_update, cyl_update};
    let c_max = 0.25;
    // 気筒ごと（E-N08）：気筒 1 が濃い（d > 0）推定を 100 回
    let mut c = vec![0.0; 4];
    for _ in 0..100 {
        c = cyl_update(&c, &[0.1, 0.0, 0.0, -0.1], 1.0, c_max);
    }
    println!("張り付いた c {c:?}");
    assert!(c.iter().all(|x| x.abs() <= c_max) && c[0] == -c_max && c[3] == c_max, "上限で切っていない");
    let back = cyl_update(&c, &[-0.01, 0.0, 0.0, 0.01], 1.0, c_max);
    println!("逆の推定を 1 回：c {back:?}");
    assert!(back[0] > -c_max && back[3] < c_max, "E-N08：逆の誤差で 1 回のうちに上限から離れない（ワインドアップ）");
    // 共通（E-N05）：φ̄_s が目標より 0.1 薄い（足りない）を 100 回の後，0.01 濃いを 1 回
    let mut cc = 0.0;
    for _ in 0..100 {
        cc = common_update(cc, 0.2, 1.0, 0.9, c_max);
    }
    assert_eq!(cc, c_max, "E-N05：上限で切っていない");
    let cb = common_update(cc, 0.2, 1.0, 1.01, c_max);
    println!("共通：張り付いた {cc}，逆の誤差を 1 回 {cb}");
    assert!(cb < c_max, "E-N05：逆の誤差で 1 回のうちに上限から離れない（ワインドアップ）");
}

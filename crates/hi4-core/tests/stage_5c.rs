//! 段階 5c の物理テスト（S-22：過給機の軸，過給圧の制御，定常点，4 気筒への組み込み）．関数の名前は確かめることの番号（K-nn）で始める．

mod common;
use common::*;
use hi4_core::thermo::RealGas;
use hi4_core::turbo::{BoostControl, Shaft, SimpleInput};
use hi4_core::{Compressor, CompressorConfig, Engine, System, SystemParts, Turbine, TurbineConfig, VolumeConfig, VolumeInit, VolumeValve, VolumeWall, Y_AIR};
use std::f64::consts::PI;

const P_ATM: f64 = 101_325.0;
const BIG: f64 = 1e12;
const CYCLE: f64 = 4.0 * PI;
const OMEGA_E: f64 = 3000.0 * PI / 30.0;

fn rpm(n: f64) -> f64 {
    n * PI / 30.0
}

fn vol(name: &str, v: f64, p: f64, t: f64, wall: Option<VolumeWall>) -> (VolumeConfig, VolumeInit) {
    (VolumeConfig { name: name.into(), volume: v, wall }, VolumeInit { p, t, y: Y_AIR })
}

/// 気筒の無い速い系（S-22 のテストの冒頭）：大気 → 弁 → コンプレッサの入口（0.5 L）→ コンプレッサ → 「サージタンク」（1 L）→ 弁（機関の代わり）→
/// 熱した容積（0.5 L．壁温 1100 K）→ タービンとウェイストゲート → 出口（0.5 L）→ 弁 → 大気．機関は気筒の無い回転（3000 rpm．サイクルの区切りだけ）．
/// 容積の番号：0 大気，1 コンプレッサの入口，2 サージタンク，3 熱した容積，4 タービンの出口．弁の番号：0 吸気，1 機関，2 ウェイストゲート，3 尾管．
struct Mock {
    a_eng: f64,
    a_wg: f64,
    omega0: f64,
    boost: Option<BoostControl>,
    shaft: bool,
    closed: bool,
    turb: TurbineConfig,
}

impl Default for Mock {
    fn default() -> Self {
        // タービンの絞りは既定の半分（気筒の無い系の流量 0.05〜0.1 kg/s に合わせる）
        Mock { a_eng: 1e-3, a_wg: 0.0, omega0: rpm(100e3), boost: None, shaft: true, closed: false, turb: TurbineConfig { a_n: 1.75e-4, a_r: 3.5e-4, ..TurbineConfig::default() } }
    }
}

impl Mock {
    fn build(&self) -> System {
        System::build(self.clone_parts()).unwrap()
    }
    fn clone_parts(&self) -> SystemParts {
        let wall = Some(VolumeWall { h: 5e4, area: 0.05, tw: 1100.0 });
        let atm = if self.closed { 5e-3 } else { BIG };
        let mut en = Engine::new(3000.0);
        en.theta0 = 0.0;
        SystemParts {
            volumes: vec![vol("大気", atm, P_ATM, 298.15, None), vol("コンプレッサの入口", 5e-4, P_ATM, 298.15, None), vol("サージタンク", 1e-3, P_ATM, 298.15, None), vol("熱した容積", 5e-4, P_ATM, 1100.0, if self.closed { None } else { wall }), vol("タービンの出口", 5e-4, P_ATM, 800.0, None)],
            valves: vec![VolumeValve { a: 0, b: 1, area: 3e-3 }, VolumeValve { a: 2, b: 3, area: self.a_eng }, VolumeValve { a: 3, b: 4, area: self.a_wg }, VolumeValve { a: 4, b: 0, area: 3e-3 }],
            compressors: vec![Compressor { inlet: 1, outlet: 2, cfg: CompressorConfig::default(), omega: self.omega0, mdot0: 0.0 }],
            turbines: vec![Turbine { inlet: 3, inlet2: None, outlet: 4, cfg: self.turb, omega: self.omega0 }],
            shafts: if self.shaft { vec![Shaft { compressor: 0, turbine: 0, i_tc: Shaft::I_TC, eta_m: Shaft::ETA_M, omega0: self.omega0 }] } else { vec![] },
            boost: self.boost,
            engine: Some(en),
            ..Default::default()
        }
    }
}

fn boost(p_target: f64, on: bool) -> Option<BoostControl> {
    Some(BoostControl { volume: 2, valve: 2, valve2: None, p_target, a_max: BoostControl::A_MAX, k_wg: BoostControl::K_WG, on, k_p: 0.0, psi_wg: 0.0, throttle: None })
}

/// K-13（E-S01）：軸の起動と停止．ω = 0 から，タービンに流れがある系で回り始める（右辺はゼロ除算をせず有限で正）．ω = 0 のタービンのトルクは E-S01 の極限の値．
/// トルクが負の右辺は ω = 0 で 0 になり，負に回らない．
#[test]
fn k13_e_s01_shaft_start_and_stop() {
    use hi4_core::turbo::{shaft_rate, turbine_torque};
    let c = TurbineConfig::default();
    let (m, dh): (f64, f64) = (0.1, 1.5e5);
    let cs = (2.0 * dh).sqrt();
    let lim = c.eta_max * c.d_t * m * dh / (cs * c.nu_opt);
    judge_a("E-S01 ω = 0 のタービンのトルクの極限", turbine_torque(&c, 0.0, m, dh) - lim, 16.0, lim);
    for w in [1e-300, 1e-6, 1.0] {
        let t = turbine_torque(&c, w, m, dh);
        assert!(t.is_finite() && t > 0.0 && (t - lim).abs() <= 1e-3 * lim.max(1.0) * w.max(1e-3), "ω {w} のトルク {t}");
    }
    let s0 = Shaft { compressor: 0, turbine: 0, i_tc: Shaft::I_TC, eta_m: Shaft::ETA_M, omega0: 0.0 };
    assert_eq!(shaft_rate(&s0, 0.0, 0.0, 1.0), 0.0, "ω = 0 で負の右辺が 0 にならない");
    assert!(shaft_rate(&s0, 0.0, 1.0, 0.0) > 0.0);
    // 系：ω = 0 から回り始める
    let mut s = Mock { omega0: 0.0, ..Default::default() }.build();
    s.step(1e-5).unwrap();
    let w1 = s.shaft_state(0).0;
    for _ in 0..10 {
        s.step(CYCLE / OMEGA_E).unwrap();
    }
    let (w, ke, clamps) = s.shaft_state(0);
    println!("K-13 起動：1 ステップ後 {w1:.3e} rad/s，10 サイクル後 {:.1} krpm（運動エネルギー {ke:.2} J），負を 0 にした回数 {clamps}", w * 30.0 / PI / 1e3);
    assert!(w1 > 0.0 && w > w1 && w.is_finite() && clamps == 0, "K-13：ω = 0 から回り始めない");
}

/// 保存（判定 A と判定 B）：閉じた速い系（大気の代わりに 5 L の容積，壁の熱なし）で，気体の全エネルギーの変化と軸が受け取った仕事の和が −(1 − η_m)∫P_t dt に合う（判定 A．段の重みの積算）．
/// 軸の運動エネルギーの変化 ½I_tc Δω² が，軸が受け取った仕事に刻みの列で 3 次で収束する（判定 B．RK3 で ω を進めるので，丸めの大きさでは合わない）．
#[test]
fn conservation_shaft_closed() {
    let run = |dth: f64| {
        let mut m = Mock { closed: true, omega0: rpm(120e3), ..Default::default() };
        m.a_wg = 2e-5;
        let mut s = m.build_with(dth);
        let a = s.totals();
        let ke0 = s.shaft_state(0).1;
        while s.time() < 0.02 - 1e-12 {
            s.step(0.02 - s.time()).unwrap();
        }
        let b = s.totals();
        (b[1] - a[1], s.shaft_work(), s.turbine_work(), s.shaft_state(0).1 - ke0, s.steps(), a[1])
    };
    let (de, ws, wt, dke, n, e0) = run(0.5f64.to_radians());
    println!("保存（軸）：気体のエネルギーの変化 {de:.4} J，軸の仕事 {ws:.4} J，∫P_t dt {wt:.4} J，½IΔω² {dke:.6} J，ステップ {n}");
    judge_a("保存（気体 + 軸 + (1 − η_m)∫P_t dt）", de + ws + (1.0 - Shaft::ETA_M) * wt, n as f64 * 3.0 * 50.0, e0.abs() + wt);
    let errs: [f64; 3] = [2.0, 1.0, 0.5].map(|d: f64| {
        let (_, ws, _, dke, _, _) = run(d.to_radians());
        (dke - ws).abs() / ws.abs()
    });
    judge_b("½IΔω² と軸の仕事", errs, 3.0, 1e-13);
}

impl Mock {
    fn build_with(&self, dth: f64) -> System {
        let mut s = self.clone_parts();
        if let Some(en) = s.engine.as_mut() {
            en.dtheta_max = dth;
        }
        System::build(s).unwrap()
    }
}

fn simple_input(p_target: f64, rpm_e: f64) -> SimpleInput {
    let v_d = 4.0 * PI / 4.0 * 0.086f64.powi(2) * 0.086;
    SimpleInput { comp: CompressorConfig::default(), turb: TurbineConfig::default(), eta_m: Shaft::ETA_M, a_wg_max: BoostControl::A_MAX, p01: P_ATM, t01: 300.0, p4: P_ATM, t03: 1100.0, p_target, eta_v: 0.95, v_d, rpm: rpm_e, phi: 1.0, af_st: 14.7, gas: hi4_core::Gas::air(), t_st: None }
}

/// K-10（判定 A）：簡易計算の解が E-M01〜E-M03 とコンプレッサの map の式を丸めの大きさで満たす（目標に届く点と届かない点）．解けない入力では記録が付き，既定の出発点が返る．
#[test]
fn k10_e_m01_e_m02_e_m03_simple_match() {
    // サージタンクの温度：コンプレッサの出口（インタークーラなし）と，インタークーラの壁温（S-22 の手順 4 の 1）
    for (target, reach, t_st) in [(130e3, true, None), (250e3, false, None), (130e3, true, Some(320.0)), (250e3, false, Some(320.0))] {
        let inp = SimpleInput { t_st, ..simple_input(target, 3000.0) };
        let r = inp.solve();
        println!("K-10 目標 {:.0} kPa，サージタンクの温度 {t_st:?}：{r:?}", target / 1e3);
        assert!(r.solved && r.reachable == reach, "K-10：解けないか，届く／届かないが違う");
        let pc = inp.p_c(r.omega, r.mdot_c);
        let (mt, pt) = inp.turbine(r.omega, r.p03);
        judge_a("K-10 map（Π_c = p_boost/p01）", inp.pi_c(r.omega, r.mdot_c) - r.p_boost / P_ATM, 1e4, r.p_boost / P_ATM);
        judge_a("K-10 E-M01（η_m P_t = P_c）", Shaft::ETA_M * pt - pc, 1e5, pc);
        judge_a("K-10 E-M02（流量の連続）", mt + r.a_wg * inp.wg_per_area(r.p03) - r.mdot_c - r.mdot_f, 1e4, r.mdot_c);
        if reach {
            assert_eq!(r.p_boost, target, "K-10 E-M03：届く点で過給圧が目標でない");
        } else {
            assert!(r.a_wg == 0.0 && r.p_boost < target, "K-10 E-M03：届かない点で A_wg が 0 でない");
        }
    }
    let r = simple_input(150e3, 60000.0).solve();
    println!("K-10 解けない入力（60 000 rpm）：{r:?}");
    assert!(!r.solved && r.omega == hi4_core::turbo::START_RPM * PI / 30.0 && r.a_wg == 0.5 * BoostControl::A_MAX, "K-10：既定の出発点が返らない");
}

fn inline4_turbo(p_target: f64) -> hi4_core::Inline4 {
    use hi4_core::{CamPhase, Combustion, CylinderConfig, CylinderWall, Dynamics, Dyno, Geometry, IgnitionControl, Inline4, Injection, TurboSetup, Valve};
    let valve = |o: f64, l: f64, d: f64| Valve { theta_o: o.to_radians(), duration: 240f64.to_radians(), lmax: l, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) };
    let comb = Combustion { control: Some(IgnitionControl::default()), ..Default::default() };
    let c = CylinderConfig { name: "気筒".into(), geom: Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }, offset: 0.0, intake: valve(350.0, 0.009, 0.033), exhaust: valve(140.0, 0.009, 0.028), combustion: Some(comb), wall: Some(CylinderWall::default()), injection: Some(Injection { phi_target: Some(1.0), ..Default::default() }) };
    let mut e = Inline4::new(c, Y_AIR, Some(RealGas::default()));
    e.reactions = true;
    e.dynamics = Some(Dynamics::new(Dyno::Fixed));
    e.turbo = Some(TurboSetup { p_target, ..TurboSetup::default() });
    e
}

/// K-11（判定 A）：4 気筒の過給の系を作った直後の ω_tc と A_wg が，簡易計算の解とちょうど同じ．
#[test]
fn k11_e_m01_e_m03_initial_from_simple() {
    for target in [130e3, 250e3] {
        let e = inline4_turbo(target);
        let r = e.simple_match().unwrap();
        let s = e.build().unwrap();
        println!("K-11 目標 {:.0} kPa：簡易計算 ω {:.1} rad/s，A_wg {:.4e}（解けた {}，届く {}）", target / 1e3, r.omega, r.a_wg, r.solved, r.reachable);
        assert_eq!(s.shaft_state(0).0, r.omega, "K-11：ω_tc の初めの値が簡易計算の解でない");
        assert_eq!(s.valve_area(0), r.a_wg, "K-11：A_wg の初めの値が簡易計算の解でない");
        assert_eq!(s.compressor_state(0).u, 0.5 * e.turbo.unwrap().comp.d_c * r.omega);
    }
}

/// K-12（判定 C．ε_cyc）：作った系列に対して，周期定常の判定（直近 10 サイクルの振れ幅）と分類が定義どおり．
#[test]
fn k12_e_s01_e_b02_steady_judgement() {
    use hi4_core::turbo::turbo_steady;
    use hi4_core::{classify, CycleClass};
    let eps = 1e-3;
    let a_max = BoostControl::A_MAX;
    // 収束する系列：定義から直接求めた始まりと合う
    let w: Vec<f64> = (0..200).map(|k| 1e4 * (1.0 + 0.2 * 0.9f64.powi(k))).collect();
    let a: Vec<f64> = (0..200).map(|k| 1e-4 * (1.0 - 0.5 * 0.8f64.powi(k))).collect();
    let want = (9..200).find(|&k| {
        let ws = &w[k - 9..=k];
        let as_ = &a[k - 9..=k];
        let sp = |x: &[f64]| x.iter().cloned().fold(f64::MIN, f64::max) - x.iter().cloned().fold(f64::MAX, f64::min);
        sp(ws) <= eps * w[k] && sp(as_) <= eps * a_max
    });
    assert_eq!(turbo_steady(&w, &a, a_max, eps), want, "K-12：収束する系列の判定");
    // 1 サイクルの差では満たすが，10 サイクルの振れ幅では満たさない遅い漂い
    let slow: Vec<f64> = (0..60).map(|k| 1e4 * (1.0 + 2e-4 * k as f64)).collect();
    let a0 = vec![0.0; 60];
    assert_eq!(turbo_steady(&slow, &a0, a_max, eps), None, "K-12：遅い漂いを周期定常にした");
    // 周期 2：始まらない，分類は周期 2
    let alt: Vec<f64> = (0..40).map(|k| 1e4 * if k % 2 == 0 { 1.0 } else { 1.01 }).collect();
    assert_eq!(turbo_steady(&alt, &a0[..40], a_max, eps), None);
    assert_eq!(classify(&alt[32..], eps), Some(CycleClass::Period2));
    assert_eq!(classify(&slow[52..], 1e-5), Some(CycleClass::Other));
}

/// K-13，K-14（判定 C．Δp_boost = 1 kPa）：速い系で，ウェイストゲートを閉じた過給圧（310 kPa）が目標（150 kPa）を超える点．
/// 上限を小さくした運転（12 サイクル）は周期定常として記録されず，分類が付く．上限を十分にした運転は周期定常として記録され，その過給圧が目標 ± 1 kPa に入る．
#[test]
fn k14_e_b01_e_b02_boost_control() {
    let mut s = Mock { boost: boost(150e3, true), ..Default::default() }.build();
    let short = hi4_core::run_boost(&mut s, 12, 1e-3).unwrap();
    println!("K-13 上限 12 サイクル：{short:?}");
    assert!(short.steady.is_none() && short.class.is_some() && short.class != Some(hi4_core::CycleClass::Steady), "K-13：上限の小さい運転を周期定常にした");
    let mut s = Mock { boost: boost(150e3, true), ..Default::default() }.build();
    let t0 = std::time::Instant::now();
    let r = hi4_core::run_boost(&mut s, 600, 1e-3).unwrap();
    let last = r.last.unwrap();
    println!("K-14：{r:?}（{:.2} s），{:.1} krpm", t0.elapsed().as_secs_f64(), last.omega * 30.0 / PI / 1e3);
    assert_eq!(r.class, Some(hi4_core::CycleClass::Steady), "K-13：周期定常として記録されない");
    assert!(r.steady.is_some() && last.a_wg > 0.0);
    let d = last.p_boost - 150e3;
    println!("K-14 過給圧 − 目標：{d:+.3} Pa（幅 1 kPa）");
    assert!(d.abs() <= 1e3, "K-14：周期定常の過給圧が目標 ± 1 kPa の外");
}

/// K-15（判定 A）：速い系で，閉じても目標に届かない点（目標 400 kPa．閉じた過給圧 310 kPa）で，A_wg が 0 のまま（ちょうど）．
#[test]
fn k15_e_b02_unreachable_stays_closed() {
    let mut s = Mock { boost: boost(400e3, true), ..Default::default() }.build();
    for _ in 0..150 {
        s.step(CYCLE / OMEGA_E).unwrap();
    }
    let a: Vec<f64> = s.boost_series().map(|r| r.a_wg).collect();
    let p = s.boost_series().last().unwrap().p_boost;
    println!("K-15：過給圧 {:.1} kPa，A_wg の最大 {:e}", p / 1e3, a.iter().cloned().fold(0.0, f64::max));
    assert!(a.iter().all(|&x| x == 0.0) && s.valve_area(2) == 0.0, "K-15：目標に届かない点で A_wg が 0 でない");
}

/// K-15 の重い条件（`npm run verify:long`）：4 気筒の燃焼の系（3000 rpm，全負荷，目標 250 kPa）で，20 サイクルの間 A_wg が 0 のまま．
#[test]
fn long_k15_inline4_unreachable() {
    let e = inline4_turbo(250e3);
    let r = e.simple_match().unwrap();
    assert!(r.solved && !r.reachable && r.a_wg == 0.0);
    let mut s = e.build().unwrap();
    for _ in 0..20 {
        s.step(CYCLE / OMEGA_E).unwrap();
    }
    let rec: Vec<_> = s.boost_series().copied().collect();
    println!("long K-15：過給圧 {:?} kPa，ω {:.1} krpm", rec.iter().map(|r| (r.p_boost / 100.0).round() / 10.0).collect::<Vec<_>>(), rec.last().unwrap().omega * 30.0 / PI / 1e3);
    assert!(rec.iter().all(|r| r.a_wg == 0.0) && s.valve_area(0) == 0.0, "long K-15：A_wg が 0 でない");
}

/// 組み込みの保存（判定 A．S-22 のテストの 8）：4 気筒の過給の系の大気の端を閉じ，気筒 1 が燃える 100° の間で，質量と元素が変わらず，
/// 全エネルギーの変化と軸が受け取った仕事の和が −W − Q_w − (1 − η_m)∫P_t dt に合う．
#[test]
fn conservation_inline4_turbo_firing() {
    let g = RealGas::default();
    let mut e = inline4_turbo(150e3);
    e.closed_ends = true;
    e.theta0 = (-30f64).to_radians() + CYCLE;
    let mut s = e.build().unwrap();
    let a = s.totals();
    let w0: f64 = (0..4).map(|n| s.cylinder(n).work_total()).sum();
    let q0: f64 = (0..4).map(|n| s.cylinder(n).heat_total()).sum();
    s.step(100f64.to_radians() / OMEGA_E).unwrap();
    let b = s.totals();
    let work: f64 = (0..4).map(|n| s.cylinder(n).work_total()).sum::<f64>() - w0;
    let heat: f64 = (0..4).map(|n| s.cylinder(n).heat_total()).sum::<f64>() - q0;
    let (ws, wt) = (s.shaft_work(), s.turbine_work());
    println!("保存（4 気筒の過給）：仕事 {work:.3} J，壁への熱 {heat:.3} J，軸の仕事 {ws:.4} J，∫P_t dt {wt:.4} J，ω {:.1} krpm", s.shaft_state(0).0 * 30.0 / PI / 1e3);
    let n_ops = s.steps() as f64 * 3.0 * 200.0;
    judge_a("保存（4 気筒の過給の質量）", b[0] - a[0], n_ops, a[0]);
    judge_a("保存（4 気筒の過給のエネルギー）", (b[1] - a[1]) + ws + work + heat + (1.0 - Shaft::ETA_M) * wt, n_ops, a[1].abs() + work.abs() + heat.abs());
    let elem = |t: &[f64; 8]| g.elements(&[t[2], 0.0, t[4], t[5] + t[3], t[6], t[7]]).0;
    let (ea, eb) = (elem(&a), elem(&b));
    for k in 0..4 {
        judge_a(&format!("保存（4 気筒の過給の元素 {k}）"), eb[k] - ea[k], n_ops, ea.iter().cloned().fold(0.0, f64::max));
    }
}

/// 設定の誤り（S-22 のテストの 9）．
#[test]
fn k15_turbo_config_errors() {
    let m = Mock::default();
    let ok = |f: &dyn Fn(&mut SystemParts)| {
        let mut p = m.clone_parts();
        f(&mut p);
        System::build(p).is_ok()
    };
    assert!(ok(&|_| {}));
    assert!(!ok(&|p| p.shafts[0].i_tc = 0.0));
    assert!(!ok(&|p| p.shafts[0].eta_m = 1.1));
    assert!(!ok(&|p| p.shafts[0].omega0 = -1.0));
    assert!(!ok(&|p| p.shafts.push(p.shafts[0])));
    assert!(!ok(&|p| p.boost = Some(BoostControl { volume: 2, valve: 2, valve2: None, p_target: 0.0, a_max: 1e-4, k_wg: 0.5, on: true, k_p: 0.0, psi_wg: 0.0, throttle: None })));
    assert!(!ok(&|p| p.boost = Some(BoostControl { volume: 2, valve: 9, valve2: None, p_target: 1e5, a_max: 1e-4, k_wg: 0.5, on: true, k_p: 0.0, psi_wg: 0.0, throttle: None })));
    assert!(!ok(&|p| p.boost = Some(BoostControl { volume: 2, valve: 2, valve2: None, p_target: 1e5, a_max: 1e-4, k_wg: -0.5, on: true, k_p: 0.0, psi_wg: 0.0, throttle: None })));
    assert!(!ok(&|p| {
        p.boost = boost(1e5, true);
        p.engine = None;
    }));
    let mut e = inline4_turbo(150e3);
    e.egr = Some(hi4_core::Egr::default());
    assert!(e.build().is_err(), "過給と EGR の組み合わせを通した");
}

/// 測ることの経過を 1 行ずつファイルに足す（時間の上限で止められても経過が残るように）．`HI4_OUT` が無ければ書かない．
fn log_line(name: &str, line: &str) {
    use std::io::Write;
    println!("{line}");
    if let Ok(dir) = std::env::var("HI4_OUT") {
        if let Ok(mut f) = std::fs::OpenOptions::new().create(true).append(true).open(format!("{dir}/{name}")) {
            let _ = writeln!(f, "{line}");
        }
    }
}

/// 測ること 1（S-22．予測として記録．判定しない．重いので手で走らせる）：4 気筒（3000 rpm，全負荷，目標 150 kPa）の定常点．上限 100 サイクル．毎サイクルの経過を残す．
#[test]
#[ignore]
fn measure_turbo_steady_inline4() {
    let e = inline4_turbo(150e3);
    let sm = e.simple_match().unwrap();
    log_line("turbo_steady.txt", &format!("簡易計算：{:.1} krpm，A {:.3e}，p03 {:.1} kPa，過給圧 {:.1} kPa（解けた {}，届く {}）", sm.omega * 30.0 / PI / 1e3, sm.a_wg, sm.p03 / 1e3, sm.p_boost / 1e3, sm.solved, sm.reachable));
    let mut s = e.build().unwrap();
    let t0 = std::time::Instant::now();
    let mut w = vec![];
    let mut a = vec![];
    for k in 1..=100 {
        s.step(CYCLE / OMEGA_E).unwrap();
        let Some(b) = s.boost_series().last().copied() else { continue };
        w.push(b.omega);
        a.push(b.a_wg);
        let st = hi4_core::turbo::turbo_steady(&w, &a, BoostControl::A_MAX, 1e-3);
        let r = s.cylinder(0).last_cycle();
        log_line(
            "turbo_steady.txt",
            &format!(
                "サイクル {k}（{:.0} s）：過給圧 {:.2} kPa，{:.2} krpm，A {:.3e}，タービンの入口 {:.1} kPa・{:.0} K，サージタンク {:.0} K，IMEP {:.3} MPa，BSFC 用の燃料 {:.3e} kg，K-12 {st:?}",
                t0.elapsed().as_secs_f64(),
                b.p_boost / 1e3,
                b.omega * 30.0 / PI / 1e3,
                b.a_wg,
                s.volume_state(3).p / 1e3,
                s.volume_state(3).t,
                s.volume_state(0).t,
                r.map_or(f64::NAN, |r| r.imep / 1e6),
                r.map_or(f64::NAN, |r| r.m_inj)
            ),
        );
        if st.is_some() {
            break;
        }
    }
}

/// 測ること 2（S-22．予測として記録．判定しない）：過渡．2000 rpm を保つ動力計の回転数の制御で，スロットルを 0.2 から 1 へ開く．毎サイクルの経過を残す．
#[test]
#[ignore]
fn measure_turbo_transient_inline4() {
    use hi4_core::{Dynamics, Dyno};
    let mut e = inline4_turbo(150e3);
    e.rpm = 2000.0;
    e.intake_psi = 0.2;
    e.dynamics = Some(Dynamics::new(Dyno::speed(2000.0)));
    let mut s = e.build().unwrap();
    let t0 = std::time::Instant::now();
    let mut t_open = f64::NAN;
    let mut t90 = None;
    for k in 0..60 {
        if k == 10 {
            s.set_link_psi(0, true, 1.0).unwrap();
            t_open = s.time();
        }
        s.step(CYCLE / s.omega()).unwrap();
        let Some(b) = s.boost_series().last().copied() else { continue };
        let tq = s.cylinder(0).last_cycle().map(|r| r.w_brake / (4.0 * PI)).unwrap_or(f64::NAN);
        if k >= 10 && t90.is_none() && b.p_boost >= 0.9 * 150e3 {
            t90 = Some(s.time() - t_open);
        }
        log_line(
            "turbo_transient.txt",
            &format!("サイクル {k}（{:.0} s）：時刻 {:.3} s，過給圧 {:.2} kPa，{:.1} krpm，A {:.3e}，機関 {:.0} rpm，軸トルク {:.1} N·m，90 % に達するまで {t90:?} s", t0.elapsed().as_secs_f64(), s.time(), b.p_boost / 1e3, b.omega * 30.0 / PI / 1e3, b.a_wg, s.omega() * 30.0 / PI, tq),
        );
    }
}

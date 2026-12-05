//! 段階 7b の物理テスト（S-30：仕事で見た損失の分解）．関数の名前は確かめることの番号（K-nn）で始める．

mod common;
use common::*;
use hi4_core::thermo::{RealGas, Warm};
use hi4_core::{CamPhase, Combustion, CylinderConfig, CylinderInit, CylinderWall, Dynamics, Dyno, EndConfig, Engine, Geometry, Heat, Injection, Link, PipeConfig, Prim, ReplayCase, System, SystemError, SystemParts, Valve, NY, Y_AIR};
use std::f64::consts::PI;

const P_ATM: f64 = 101_325.0;
const CYCLE_T: f64 = 4.0 * PI / (3000.0 * PI / 30.0);

fn rho_pt(g: &RealGas, p: f64, t: f64, y: &[f64; NY]) -> f64 {
    let mut w = Warm::default();
    let mut rho = p / (g.r_air() * t);
    for _ in 0..60 {
        rho = p / (g.props(t, rho, y, &mut w).unwrap().r * t);
    }
    rho
}

/// 速い系の設定（S-29 のテストの 1 気筒の系）：変えるところだけを与える．
#[derive(Clone, Copy)]
struct Setup {
    fire: bool,
    wall: bool,
    /// 吸気弁の開きと期間，排気弁の開きと期間 [deg]
    valves: [f64; 4],
    /// 噴射の始まり [deg]
    inj: f64,
    dyno: Dyno,
    losses: bool,
    split: bool,
}

impl Default for Setup {
    fn default() -> Self {
        Setup { fire: true, wall: true, valves: [350.0, 240.0, 140.0, 240.0], inj: 440.0, dyno: Dyno::Fixed, losses: true, split: true }
    }
}

fn build(u: Setup) -> Result<System, SystemError> {
    let g = RealGas::default();
    let pipe = |hot: bool| {
        let mut c = PipeConfig::uniform(air(), 7, 0.3, 0.025);
        c.real = Some(g.clone());
        c.reactions = true;
        if hot {
            c.heat = Some(Heat { kh: 1.0, tw: 500.0 });
        }
        (c, vec![Prim { rho: rho_pt(&g, P_ATM, 300.0, &Y_AIR), u: 0.0, p: P_ATM, y: Y_AIR }; 7])
    };
    let valve = |open: f64, dur: f64, d: f64| Valve { theta_o: open.to_radians(), duration: dur.to_radians(), lmax: 0.009, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) };
    let cyl = CylinderConfig {
        name: "気筒".into(),
        geom: Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 },
        offset: 0.0,
        intake: valve(u.valves[0], u.valves[1], 0.033),
        exhaust: valve(u.valves[2], u.valves[3], 0.028),
        combustion: u.fire.then(Combustion::default),
        wall: u.wall.then(CylinderWall::default),
        injection: u.fire.then(|| Injection { phi_target: Some(1.0), theta_inj: u.inj.to_radians(), ..Default::default() }),
    };
    let atm = || Link::Fixed(EndConfig { psi: 1.0, p0: P_ATM, t0: 300.0, y0: Y_AIR });
    let mut en = Engine::new(3000.0);
    en.theta0 = PI;
    en.dtheta_max = 1f64.to_radians();
    en.dynamics = Some(Dynamics::new(u.dyno));
    System::build(SystemParts {
        pipes: vec![pipe(false), pipe(true)],
        cylinders: vec![(cyl, CylinderInit { p: P_ATM, t: 300.0, y: Y_AIR, burned: None })],
        links: vec![[atm(), Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, atm()]],
        engine: Some(en),
        real: Some(g),
        reactions: true,
        losses: u.losses,
        loss_split: u.split,
        ..Default::default()
    })
}

/// `n` 個目の閉じた区間の終わり（排気弁の開き）でちょうど止める．
fn run_to_evo(s: &mut System, n: usize) {
    let mut seen = 0;
    let mut last = f64::NAN;
    while seen < n {
        s.step_once(f64::INFINITY).unwrap();
        if let Some(r) = s.closed_record(0) {
            if r.th_evo != last {
                last = r.th_evo;
                seen += 1;
            }
        }
    }
}

/// K-138（判定 A）：何も理想に戻さずに計算し直した閉じた区間の図示仕事と，排気弁の開きの時点の筒内の状態が，もとの解と一致する．
/// 吸気弁の閉じの時点に気化していない液体の燃料が残っていても一致する（利用者の指摘）．
#[test]
fn k138_e_lb01_replay_matches() {
    let mut s = build(Setup::default()).unwrap();
    run_to_evo(&mut s, 3);
    let rec = s.closed_record(0).unwrap().clone();
    let r = s.closed_replay(0, ReplayCase::Actual).unwrap();
    let (m, u, y) = s.cylinder(0).totals();
    let c = s.cylinder(0);
    println!(
        "K-138：閉じた区間 {:.1}°〜{:.1}°（{} ステップ），W_c1 {:.6} J，計算し直し {:.6} J，差 {:.3e}；吸気弁の閉じの時点の液体の燃料 {:.3e} kg（気体 {:.3e} kg），η_b {:.5}，E_rel {:.2} J",
        rec.th_ivc.to_degrees(),
        rec.th_evo.to_degrees(),
        rec.steps,
        rec.w_c1,
        r.work,
        r.work - rec.w_c1,
        rec.m_liquid,
        rec.m,
        rec.eta_b,
        rec.e_rel
    );
    assert!(rec.m_liquid > 0.0, "吸気弁の閉じの時点に液体の燃料が残る条件になっていない");
    assert!(!rec.misfire && rec.eta_b > 0.9 && rec.e_rel > 0.0);
    // 同じコード，同じ刻み，同じ状態の写しなので，ビットまで同じ
    assert_eq!(r.work, rec.w_c1, "K-138：計算し直した図示仕事がもとの解と違う");
    assert_eq!(r.steps, rec.steps);
    assert_eq!((r.mass, r.energy, r.y), (m + c.liquid_fuel(), u + c.liquid_fuel() * c.liquid_enthalpy(), y), "K-138：排気弁の開きの時点の筒内の状態がもとの解と違う");
    assert_eq!(r.eta_b, rec.eta_b);
}

/// K-139（判定 B）：弁が下死点で閉じて下死点で開く設定で，組成を凍結して比熱を一定にした場合の図示仕事を E_rel で割った値が，1 − ε^(1−γ) に一致する
/// （式から直接求めるので丸めの大きさ）．
#[test]
fn k139_e_lb04_e_lb09_otto_limit() {
    // 吸気弁 360°〜540°（下死点で閉じる），排気弁 180°（下死点で開く）〜360°
    let mut s = build(Setup { valves: [360.0, 180.0, 180.0, 180.0], ..Setup::default() }).unwrap();
    s.step(3.0 * CYCLE_T).unwrap();
    let rec = s.closed_record(0).unwrap().clone();
    let sp = s.loss_split().unwrap();
    let eta5 = sp.w_c5 / sp.e_rel;
    println!("K-139：閉じた区間 {:.1}°〜{:.1}°，γ {:.6}，W_c5/E_rel {:.12}，1 − ε^(1−γ) {:.12}，差 {:.3e}", rec.th_ivc.to_degrees(), rec.th_evo.to_degrees(), sp.gamma, eta5, sp.eta_otto, eta5 - sp.eta_otto);
    assert!(sp.e_rel > 0.0 && (rec.v_ivc - rec.v_evo).abs() <= 1e-12 * rec.v_ivc);
    judge_b("K-139 W_c5/E_rel − η_otto", [(eta5 - sp.eta_otto).abs(); 3], 1.0, 1e-12);
}

/// 場合 3 の燃焼の固定（判定 A．S-30 のテストの 3）：筒内の壁の熱を初めから切った系では，壁への熱を 0 にした計算し直しが，もとの解と一致する．
/// 場合 4 の保存（判定 A．テストの 4）：上死点での瞬間の燃焼で，内部エネルギーの変化が −W に合い，質量と成分の元が変わらず，燃えた割合が η_b．
/// 指標の定義どおり（テストの 5）．
#[test]
fn replay_cases_and_indices() {
    // 場合 3：壁の熱の無い系
    let mut s = build(Setup { wall: false, ..Setup::default() }).unwrap();
    run_to_evo(&mut s, 3);
    let rec = s.closed_record(0).unwrap().clone();
    let r3 = s.closed_replay(0, ReplayCase::NoWallHeat).unwrap();
    println!("場合 3（壁の熱の無い系）：W_c1 {:.6} J，計算し直し {:.6} J，η_b {:.6}（もと {:.6}）", rec.w_c1, r3.work, r3.eta_b, rec.eta_b);
    judge_a("場合 3：燃焼の始まりと期間を固定した計算し直し − もとの解", r3.work - rec.w_c1, rec.steps as f64 * 3.0 * 40.0, rec.w_c1.abs() + rec.e_rel);
    judge_a("場合 3：燃えた割合", r3.eta_b - rec.eta_b, 100.0, 1.0);

    // 場合 4：壁の熱のある系
    let mut s = build(Setup::default()).unwrap();
    s.step(3.0 * CYCLE_T).unwrap();
    let rec = s.closed_record(0).unwrap().clone();
    let (r1, r3, r4) = (s.closed_replay(0, ReplayCase::Actual).unwrap(), s.closed_replay(0, ReplayCase::NoWallHeat).unwrap(), s.closed_replay(0, ReplayCase::InstantTdc).unwrap());
    println!("図示仕事：場合 1 {:.3} J，場合 3 {:.3} J，場合 4 {:.3} J（ステップ {}，{}，{}）", r1.work, r3.work, r4.work, r1.steps, r3.steps, r4.steps);
    let n_ops = r4.steps as f64 * 3.0 * 40.0;
    judge_a("場合 4：ΔU + W（断熱）", r4.du + r4.work, n_ops, r4.energy.abs() + r4.work.abs());
    judge_a("場合 3：ΔU + W（断熱）", r3.du + r3.work, n_ops, r3.energy.abs() + r3.work.abs());
    judge_a("場合 4：質量", r4.mass - (rec.m + rec.m_liquid), n_ops, rec.m);
    // 空気の元（未燃 + 既燃）と燃料の元（未燃 + 既燃 + 液体）が変わらない
    judge_a("場合 4：空気の元", (r4.y[0] + r4.y[2]) - (r1.y[0] + r1.y[2]), n_ops, rec.m);
    assert_eq!(r4.eta_b, rec.eta_b, "場合 4：燃えた割合が実際の解の η_b と違う");
    // 上死点で刻みを切る（利用者の指摘）：もとの刻みより 1 つ多い
    assert_eq!(r4.steps, rec.steps + 1, "場合 4：上死点で刻みを切っていない");
    assert!(r3.work > r1.work && r4.work > r3.work, "壁の熱を切ると仕事が増え，上死点で燃やすとさらに増えるはず");

    // 指標：E-LB10 の両辺
    let sp = s.loss_split().unwrap();
    let l = *s.loss_series().last().unwrap();
    println!("分解：η_otto {:.4}（γ {:.4}），η_comb η_ig {:.4}，弁の時期 {:?}，冷却 {:?}，時間 {:?}，実在の気体 {:?}，未燃 {:?}，残り {:?}", sp.eta_otto, sp.gamma, l.eta_comb.unwrap() * l.eta_ig.unwrap(), sp.d_open, sp.d_cool, sp.d_time, sp.d_gas, sp.d_ub, sp.d_rest);
    let rhs = l.eta_comb.unwrap() * l.eta_ig.unwrap() - sp.d_open.unwrap() + sp.d_cool.unwrap() + sp.d_time.unwrap() + sp.d_gas.unwrap() + sp.d_ub.unwrap() + sp.d_rest.unwrap();
    judge_a("E-LB10 の両辺", sp.eta_otto - rhs, 32.0, 1.0);
    assert_eq!((sp.w_c1, sp.w_c3, sp.w_c4), (rec.w_c1, r3.work, r4.work));
    assert!(sp.d_cool.unwrap() > 0.0 && sp.d_time.unwrap() > 0.0, "冷却損失と時間損失は正のはず");
}

fn fingerprint(s: &System) -> String {
    format!("{:?} {:?} {:?} {:?} {:?} {:?}", s.totals(), s.cylinder(0).state_now(), s.cylinder(0).last_cycle(), s.pipe(1).prim(3), s.rotation_totals(), s.steps())
}

/// 「無い」と誤り（S-30 のテストの 6），切なら変わらない（テストの 7）．
#[test]
fn loss_split_none_errors_off() {
    // モータリング：指標は「無い」
    let mut s = build(Setup { fire: false, ..Setup::default() }).unwrap();
    s.step(2.5 * CYCLE_T).unwrap();
    let sp = s.loss_split().unwrap();
    println!("モータリング：{sp:?}");
    assert!(sp.d_ub.is_none() && sp.d_cool.is_none() && sp.d_time.is_none() && sp.d_gas.is_none() && sp.d_open.is_none() && sp.d_rest.is_none());
    assert!(sp.e_rel.abs() < 1e-6 && sp.w_c1.is_finite() && sp.w_c5.is_finite());
    // 記録がまだ無い
    let s0 = build(Setup::default()).unwrap();
    assert!(s0.loss_split().is_err() && s0.closed_replay(0, ReplayCase::Actual).is_err());
    // 回転数が自由な運転，損失の内訳を切った系
    assert!(matches!(build(Setup { dyno: Dyno::Torque(0.0), ..Setup::default() }), Err(SystemError::Config(_))));
    assert!(matches!(build(Setup { losses: false, ..Setup::default() }), Err(SystemError::Config(_))));
    // 噴射の始まりが閉じた区間の中（吸気弁の閉じ 590° の後の 600°）
    let mut s = build(Setup { inj: 600.0, ..Setup::default() }).unwrap();
    s.step(2.5 * CYCLE_T).unwrap();
    assert!(s.closed_record(0).unwrap().inj_inside);
    assert!(matches!(s.loss_split(), Err(SystemError::Config(_))), "噴射の始まりが閉じた区間の中にある設定を通した");
    // 切なら変わらない：損失の分解を切った計算は，損失の内訳だけの計算と同じで，記録を持たない
    let run = |split: bool, losses: bool| {
        let mut s = build(Setup { split, losses, ..Setup::default() }).unwrap();
        s.step(1.5 * CYCLE_T).unwrap();
        (fingerprint(&s), s.closed_record(0).is_some())
    };
    let (a, b) = (run(false, true), run(false, false));
    assert_eq!(a.0, b.0, "損失の分解を切った計算が変わる");
    assert!(!a.1 && run(true, true).1);
}

/// 重い条件（`npm run verify:long`．S-30 のテストの 8）：4 気筒の過給の系の 3 サイクル目で，K-138 を 4 気筒とも．
#[test]
fn long_k138_inline4_turbo() {
    let valve = |o: f64, d: f64| Valve { theta_o: o.to_radians(), duration: 240f64.to_radians(), lmax: 0.009, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) };
    let comb = Combustion { control: Some(IgnitionControl::default()), ..Default::default() };
    let c = CylinderConfig { name: "気筒".into(), geom: Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }, offset: 0.0, intake: valve(350.0, 0.033), exhaust: valve(140.0, 0.028), combustion: Some(comb), wall: Some(CylinderWall::default()), injection: Some(Injection { phi_target: Some(1.0), ..Default::default() }) };
    let mut e = Inline4::new(c, Y_AIR, Some(RealGas::default()));
    e.reactions = true;
    e.dynamics = Some(Dynamics::new(Dyno::Fixed));
    e.turbo = Some(TurboSetup::default());
    e.losses = true;
    e.loss_split = true;
    let mut s = e.build().unwrap();
    s.step(3.0 * CYCLE_T).unwrap();
    for i in 0..4 {
        let rec = s.closed_record(i).unwrap().clone();
        let r = s.closed_replay(i, ReplayCase::Actual).unwrap();
        println!("long K-138 気筒 {}：W_c1 {:.4} J，計算し直し {:.4} J（{} ステップ）", i + 1, rec.w_c1, r.work, rec.steps);
        assert_eq!(r.work, rec.w_c1, "long K-138 気筒 {}", i + 1);
    }
    let sp = s.loss_split().unwrap();
    println!("4 気筒（過給）の分解：{sp:?}");
    assert!(sp.d_rest.is_some());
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

use hi4_core::{IgnitionControl, Inline4, TurboSetup};

/// 4 気筒の全負荷を 16 サイクル回し，16 サイクル目の分解を記録する．気筒の平均の点火時期を返す．
fn split_case(name: &str, rpm: f64, turbo: bool, comb: Combustion) -> f64 {
    let valve = |o: f64, d: f64| Valve { theta_o: o.to_radians(), duration: 240f64.to_radians(), lmax: 0.009, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) };
    let c = CylinderConfig { name: "気筒".into(), geom: Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }, offset: 0.0, intake: valve(350.0, 0.033), exhaust: valve(140.0, 0.028), combustion: Some(comb), wall: Some(CylinderWall::default()), injection: Some(Injection { phi_target: Some(1.0), ..Default::default() }) };
    let mut e = Inline4::new(c, Y_AIR, Some(RealGas::default()));
    e.rpm = rpm;
    e.reactions = true;
    e.dynamics = Some(Dynamics::new(Dyno::Fixed));
    e.losses = true;
    e.loss_split = true;
    if turbo {
        e.turbo = Some(TurboSetup::default());
    }
    let mut s = e.build().unwrap();
    let t0 = std::time::Instant::now();
    let period = 4.0 * PI / (rpm * PI / 30.0);
    for _ in 0..16 {
        s.step(period).unwrap();
    }
    let t_run = t0.elapsed().as_secs_f64();
    let t1 = std::time::Instant::now();
    let sp = s.loss_split().unwrap();
    let t_split = t1.elapsed().as_secs_f64();
    let r = *s.loss_series().last().unwrap();
    let recs: Vec<_> = (0..4).map(|i| *s.cylinder(i).cycle_series().last().unwrap()).collect();
    let ign = recs.iter().map(|x| x.theta_ign).sum::<f64>() / 4.0;
    let t50 = recs.iter().filter_map(|x| x.theta_50).sum::<f64>() / 4.0;
    let ik = recs.iter().map(|x| x.ik_e).fold(0.0, f64::max);
    let pc = |x: Option<f64>| 100.0 * x.unwrap_or(f64::NAN);
    let prod = r.eta_comb.unwrap_or(f64::NAN) * r.eta_ig.unwrap_or(f64::NAN);
    log_line(
        "split.txt",
        &format!(
            "{name}（16 サイクル目，{t_run:.0} s，分解 {t_split:.2} s）：点火 {:.2}°，θ_50 {:.2}°，I_K,e の最大 {ik:.3}；γ {:.4}，η_otto {:.2} %，未燃 {:.2} %，冷却 {:.2} %，時間 {:.2} %，気体の性質 {:.2} %，閉じた区間の外の仕事（得．E-LB12）{:+.2} %，残り {:+.3} %，η_comb η_ig {:.2} %；W_c1 {:.1} J，W_c3 {:.1} J，W_c4 {:.1} J，W_c5 {:.1} J，E_rel {:.1} J，E_f {:.1} J",
            ign.to_degrees(),
            t50.to_degrees(),
            sp.gamma,
            100.0 * sp.eta_otto,
            pc(sp.d_ub),
            pc(sp.d_cool),
            pc(sp.d_time),
            pc(sp.d_gas),
            pc(sp.d_open),
            pc(sp.d_rest),
            100.0 * prod,
            sp.w_c1,
            sp.w_c3,
            sp.w_c4,
            sp.w_c5,
            sp.e_rel,
            r.e_fuel
        ),
    );
    ign
}

/// 測ること（S-30 の 1〜3．予測として記録．判定しない．重いので手で走らせる）：4 気筒（NA と過給．3000 rpm と 2000 rpm，全負荷）の 16 サイクル目の分解，
/// NA 3000 rpm で点火時期を制御の値から 10° 遅らせたときの分解，速さ．
#[test]
#[ignore]
fn measure_loss_split() {
    let ctl = || Combustion { control: Some(IgnitionControl::default()), ..Default::default() };
    std::thread::scope(|sc| {
        sc.spawn(|| {
            let ign = split_case("NA 3000 rpm 全負荷", 3000.0, false, ctl());
            split_case("NA 3000 rpm 全負荷（点火を 10° 遅角．固定）", 3000.0, false, Combustion { ignition: ign + 10f64.to_radians(), control: None, ..Default::default() });
        });
        sc.spawn(|| {
            split_case("NA 2000 rpm 全負荷", 2000.0, false, ctl());
            split_case("過給 3000 rpm 全負荷", 3000.0, true, ctl());
            split_case("過給 2000 rpm 全負荷", 2000.0, true, ctl());
        });
    });
    // 速さ：分解を入れたときと切ったときの 1 ステップの時間（速い系，2 サイクル）と，計算し直し 1 回の時間
    for on in [false, true] {
        let mut s = build(Setup { split: on, ..Default::default() }).unwrap();
        let t0 = std::time::Instant::now();
        s.step(2.0 * CYCLE_T).unwrap();
        log_line("split.txt", &format!("速さ（1 気筒の速い系．損失の分解 {on}）：1 ステップ {:.2} µs（{} ステップ）", t0.elapsed().as_secs_f64() / s.steps() as f64 * 1e6, s.steps()));
        if on {
            let steps = s.closed_record(0).unwrap().steps;
            for (name, case) in [("何も変えない", ReplayCase::Actual), ("壁の熱を切る", ReplayCase::NoWallHeat), ("上死点で一度に燃やす", ReplayCase::InstantTdc)] {
                let t0 = std::time::Instant::now();
                let n = 20;
                for _ in 0..n {
                    std::hint::black_box(s.closed_replay(0, case).unwrap());
                }
                log_line("split.txt", &format!("速さ（計算し直し 1 回．{name}．閉じた区間 {steps} ステップ）：{:.2} ms", t0.elapsed().as_secs_f64() / n as f64 * 1e3));
            }
        }
    }
}

/// 測ること（S-30 の 2 の続き．記録）：NA 3000 rpm 全負荷で，点火時期を固定して振る（上死点前 20°，10°）．
#[test]
#[ignore]
fn measure_loss_split_ignition() {
    std::thread::scope(|sc| {
        for deg in [-20.0f64, -10.0] {
            sc.spawn(move || split_case(&format!("NA 3000 rpm 全負荷（点火 {deg:.0}°．固定）"), 3000.0, false, Combustion { ignition: deg.to_radians(), control: None, ..Default::default() }));
        }
    });
}

/// 記録（判定しない）：弁の時期の分（E-LB12）の中身．速い系の 3 サイクル目で，図示仕事の積算を，下死点 → 吸気弁の閉じ，排気弁の開き → 下死点に分けて読む．
#[test]
#[ignore]
fn measure_open_parts() {
    let mut s = build(Setup::default()).unwrap();
    s.step(2.0 * CYCLE_T).unwrap();
    let th0 = s.theta();
    // 3 サイクル目の初め（膨張の後の下死点）からの角度 [deg] と，図示仕事の積算
    let mut pts: Vec<(f64, f64)> = vec![(0.0, s.cylinder(0).work_total())];
    while s.theta() - th0 < 4.0 * PI - 1e-9 {
        s.step_once(f64::INFINITY).unwrap();
        pts.push(((s.theta() - th0).to_degrees(), s.cylinder(0).work_total()));
    }
    let at = |deg: f64| {
        let j = pts.partition_point(|p| p.0 < deg).clamp(1, pts.len() - 1);
        let (a, b) = (pts[j - 1], pts[j]);
        a.1 + (b.1 - a.1) * (deg - a.0) / (b.0 - a.0)
    };
    // サイクルの初めは 180°（下死点）．圧縮の下死点 540°，吸気弁の閉じ 590°，排気弁の開き 860°，膨張の下死点 900°
    let w = |a: f64, b: f64| at(b - 180.0) - at(a - 180.0);
    let rec = *s.loss_series().last().unwrap();
    let cr = s.closed_record(0).unwrap().clone();
    log_line(
        "split.txt",
        &format!(
            "弁の時期の分の中身（1 気筒の速い系，3 サイクル目．最後の点 {:.3}°）：下死点 → 吸気弁の閉じ {:+.2} J，閉じた区間 {:.2} J（記録 {:.2} J），排気弁の開き → 下死点 {:+.2} J；W_i − W_p {:.2} J，W_i − W_p − W_c1 {:+.2} J，E_f {:.1} J",
            pts.last().unwrap().0,
            w(540.0, 590.0),
            w(590.0, 860.0),
            cr.w_c1,
            w(860.0, 900.0),
            rec.w_ind - rec.w_pump,
            rec.w_ind - rec.w_pump - cr.w_c1,
            rec.e_fuel
        ),
    );
}

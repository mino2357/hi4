//! 段階 7a の物理テスト（S-29：損失の内訳）．関数の名前は確かめることの番号（K-nn）で始める．

mod common;
use common::*;
use hi4_core::loss::LossRecord;
use hi4_core::thermo::{RealGas, Warm, ATOMS, CO, CO2, H2, H2O, N2, NS, O2};
use hi4_core::{CamPhase, Combustion, CylinderConfig, CylinderInit, CylinderWall, Dynamics, Dyno, EndConfig, Engine, Geometry, Heat, Injection, Link, PipeConfig, Prim, System, SystemParts, Valve, NY, Y_AIR};
use std::f64::consts::PI;

const P_ATM: f64 = 101_325.0;
const CYCLE_T: f64 = 4.0 * PI / (3000.0 * PI / 30.0);

fn valve(open_deg: f64, lmax: f64, d: f64) -> Valve {
    Valve { theta_o: open_deg.to_radians(), duration: 240f64.to_radians(), lmax, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) }
}

fn rho_pt(g: &RealGas, p: f64, t: f64, y: &[f64; NY]) -> f64 {
    let mut w = Warm::default();
    let mut rho = p / (g.r_air() * t);
    for _ in 0..60 {
        rho = p / (g.props(t, rho, y, &mut w).unwrap().r * t);
    }
    rho
}

/// 速い系（S-29 のテスト）：1 気筒（直噴，目標の当量比 `phi`．`fire` が偽ならモータリング），吸気と排気の管（排気の管に壁の熱．壁温 500 K），
/// 6 成分の気体，反応あり，筒内の壁の熱あり，3000 rpm（回転数は一定），刻みの上限 1°．弁の重なりは 30°（吹き抜けと逆流がある）．
fn single(phi: f64, fire: bool, losses: bool) -> System {
    let g = RealGas::default();
    let pipe = |len: f64, n: usize, hot: bool| {
        let mut c = PipeConfig::uniform(air(), n, len, 0.025);
        c.real = Some(g.clone());
        c.reactions = true;
        if hot {
            c.heat = Some(Heat { kh: 1.0, tw: 500.0 });
        }
        (c, vec![Prim { rho: rho_pt(&g, P_ATM, 300.0, &Y_AIR), u: 0.0, p: P_ATM, y: Y_AIR }; n])
    };
    let cyl = CylinderConfig {
        name: "気筒".into(),
        geom: Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 },
        offset: 0.0,
        intake: valve(350.0, 0.009, 0.033),
        exhaust: valve(140.0, 0.009, 0.028),
        combustion: fire.then(Combustion::default),
        wall: Some(CylinderWall::default()),
        injection: fire.then(|| Injection { phi_target: Some(phi), ..Default::default() }),
    };
    let atm = || Link::Fixed(EndConfig { psi: 1.0, p0: P_ATM, t0: 300.0, y0: Y_AIR });
    let mut en = Engine::new(3000.0);
    en.theta0 = PI;
    en.dtheta_max = 1f64.to_radians();
    en.dynamics = Some(Dynamics::new(Dyno::Fixed));
    System::build(SystemParts {
        pipes: vec![pipe(0.3, 7, false), pipe(0.3, 7, true)],
        cylinders: vec![(cyl, CylinderInit { p: P_ATM, t: 300.0, y: Y_AIR, burned: None })],
        links: vec![[atm(), Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, atm()]],
        engine: Some(en),
        real: Some(g),
        reactions: true,
        losses,
        ..Default::default()
    })
    .unwrap()
}

/// 2 サイクル回して，2 サイクル目の内訳と，その間の筒内の ∮p dV（S-08 の積算から別に求めた値）とステップの数を返す．
fn second_cycle(phi: f64, fire: bool) -> (LossRecord, f64, f64) {
    let mut s = single(phi, fire, true);
    s.step(CYCLE_T).unwrap();
    let w0 = s.cylinder(0).work_total();
    let n0 = s.steps();
    s.step(CYCLE_T).unwrap();
    let rec: Vec<LossRecord> = s.loss_series().copied().collect();
    assert_eq!(rec.len(), 2, "サイクルの区切りごとに記録が 1 つ");
    (rec[1], s.cylinder(0).work_total() - w0, (s.steps() - n0) as f64)
}

fn show(name: &str, r: &LossRecord) {
    let pc = |x: f64| 100.0 * x / r.e_fuel;
    println!(
        "{name}：E_f {:.2} J；軸 {:.1} %，摩擦 {:.1} %，筒内の壁 {:.1} %，管の壁 {:.1} %，排気の顕熱 {:.1} %，未燃（燃料）{:.2} %，未燃（気体）{:.2} %，ε_res {:+.2} %（たまった分 {:+.2} %）；W_i {:.2} J，W_p {:.2} J；効率 {:?} {:?} {:?} {:?}",
        r.e_fuel,
        pc(r.w_brake),
        pc(r.w_fric),
        pc(r.q_cyl),
        pc(r.q_pipe),
        pc(r.dh_sens),
        pc(r.e_ub_f),
        pc(r.e_ub_g),
        pc(r.eps_res),
        pc(r.de_stored),
        r.w_ind,
        r.w_pump,
        r.eta_comb.map(|x| (x * 1e4).round() / 1e4),
        r.eta_ig.map(|x| (x * 1e4).round() / 1e4),
        r.eta_ge.map(|x| (x * 1e4).round() / 1e4),
        r.eta_me.map(|x| (x * 1e4).round() / 1e4)
    );
}

/// K-133（判定 A）：ポンプ仕事と，圧縮と膨張の分の和が，図示仕事（筒内の積算から別に求めた ∮p dV）に一致する．
/// K-137（判定 A）：4 つの効率の積が，正味熱効率 W_b/E_f に一致する．
/// 保存（判定 A．S-29 のテストの 3）：周期定常でないサイクルで，ε_res − ΔE_st − (W_i − W_b − W_f) が丸めの大きさ．過濃の運転では未燃の気体が出る．
#[test]
fn k133_k137_e_a11_e_a23_loss_breakdown() {
    let res: Vec<_> = std::thread::scope(|sc| [1.0, 1.2].map(|phi| sc.spawn(move || second_cycle(phi, true))).into_iter().map(|h| h.join().unwrap()).collect());
    for (phi, (r, w_cyl, steps)) in [1.0, 1.2].iter().zip(&res) {
        show(&format!("φ {phi}"), r);
        let n_ops = steps * 3.0 * 40.0;
        // K-133
        judge_a(&format!("K-133 φ {phi}：W_p + 圧縮と膨張 − ∮p dV"), r.w_pump + r.strokes[0] + r.strokes[3] - w_cyl, n_ops, w_cyl.abs() + r.strokes.iter().map(|x| x.abs()).sum::<f64>());
        assert!(r.w_pump == r.strokes[1] + r.strokes[2] && r.w_ind == r.strokes.iter().sum::<f64>(), "行程の分け方が定義と違う");
        assert!(r.strokes[0] > 0.0 && r.strokes[3] < 0.0, "膨張は正，圧縮は負のはず：{:?}", r.strokes);
        // K-137
        let (a, b, c, d) = (r.eta_comb.unwrap(), r.eta_ig.unwrap(), r.eta_ge.unwrap(), r.eta_me.unwrap());
        judge_a(&format!("K-137 φ {phi}：4 つの効率の積 − W_b/E_f"), a * b * c * d - r.w_brake / r.e_fuel, 16.0, 1.0);
        // 保存
        let scale = r.e_fuel.abs() + r.dh_sens.abs() + r.q_cyl.abs() + r.w_ind.abs();
        judge_a(&format!("保存 φ {phi}：ε_res − ΔE_st − (W_i − W_b − W_f)"), r.eps_res - r.de_stored - (r.w_ind - r.w_brake - r.w_fric), n_ops, scale);
        assert!(r.e_fuel > 0.0 && r.q_cyl > 0.0 && r.q_pipe > 0.0 && r.dh_sens > 0.0, "内訳の符号：{r:?}");
    }
    // 過濃では未燃の気体（CO，H2）が出る．理論混合比より多い
    let (lean, rich) = (res[0].0, res[1].0);
    println!("未燃（気体）：φ 1.0 {:.3} J，φ 1.2 {:.3} J", lean.e_ub_g, rich.e_ub_g);
    assert!(rich.e_ub_g > 0.0 && rich.e_ub_g > 5.0 * lean.e_ub_g.max(0.0), "過濃で未燃の気体が増えない");
}

/// H_{u,i} の定義どおり（判定 A．S-29 のテストの 4）：過濃の既燃ガス（燃料の蒸気，CO，H2 を含む）の 1 kg を，基準の温度で酸素を足して完全に酸化したときの
/// enthalpy の差（熱物性の関数から）が，Y_f H_{u,f} + Σ n_i (H_{u,i} M_i) に一致する．完全に燃えた気体では 0．液体の低位発熱量が設定の値に合う．
#[test]
fn heating_values_definition() {
    let g = RealGas::default();
    let (q, hu_f) = g.heating_values();
    let t0 = 298.15;
    let mut w = Warm::default();
    // 過濃の既燃ガス（当量比 1.3）に，未燃の空気と燃料の蒸気を少し混ぜ，CO を足す
    let af = g.af_st() / 1.3;
    // 6 成分の組成：未燃の空気，燃料の蒸気，既燃の空気の分，既燃の燃料の分（この 4 つの和が 1）と，その中の CO，NO の質量分率
    let y: [f64; NY] = [0.02, 0.01, 0.97 * af / (1.0 + af), 0.97 / (1.0 + af), 0.03, 0.0];
    // 高い温度の拘束した平衡の組成（CO，H2 などを含む）を，そのまま凍結して基準の温度へ持ってくる
    let rho = rho_pt(&g, 2.0 * P_ATM, 2000.0, &y);
    let n = g.composition(2000.0, rho, &y, &mut w).unwrap();
    let nf = y[1] / g.m_f;
    let mass: f64 = (0..NS).map(|j| n[j] * hi4_core::thermo::molar_mass(j)).sum::<f64>() + y[1];
    judge_a("組成の質量の和 − 1", mass - 1.0, 100.0, 1.0);
    assert!(n[CO] > 1e-3 && n[H2] > 1e-4, "CO と H2 を含む組成になっていない：{n:?}");
    // 完全に酸化した後の組成（原子の数から．酸素が足りない分は負の O2 = 外から足す酸素）
    let mut atoms = [nf * g.n_c, nf * g.n_c * g.y_hc, 0.0, 0.0];
    for j in 0..NS {
        for (a, at) in atoms.iter_mut().zip(ATOMS[j]) {
            *a += n[j] * at;
        }
    }
    let mut prod = [0.0; NS];
    prod[CO2] = atoms[0];
    prod[H2O] = 0.5 * atoms[1];
    prod[N2] = 0.5 * atoms[3];
    prod[O2] = 0.5 * (atoms[2] - 2.0 * atoms[0] - 0.5 * atoms[1]);
    assert!(prod[O2] < 0.0, "過濃のはず（酸素を外から足す）");
    let (h_mix, _) = g.frozen_hs(&n, nf, t0);
    let (h_prod, _) = g.frozen_hs(&prod, 0.0, t0);
    let chem: f64 = y[1] * hu_f + n.iter().zip(&q).map(|(n, q)| n * q).sum::<f64>();
    println!("H_u,i：CO {:.4} MJ/kg，H2 {:.3} MJ/kg，燃料の蒸気 {:.4} MJ/kg；混合気の化学エネルギー {:.6e} J/kg（enthalpy の差 {:.6e}）", q[CO] / hi4_core::thermo::molar_mass(CO) / 1e6, q[H2] / hi4_core::thermo::molar_mass(H2) / 1e6, hu_f / 1e6, chem, h_mix - h_prod);
    judge_a("H_u,i の定義（enthalpy の差）", chem - (h_mix - h_prod), 400.0, h_mix.abs() + h_prod.abs());
    assert!(q[CO2] == 0.0 && q[H2O] == 0.0 && q[N2] == 0.0 && q[O2] == 0.0, "完全に酸化した種の発熱量が 0 でない");
    // 完全に燃えた気体（希薄の既燃ガス．低い温度）では 0
    let af = g.af_st() / 0.8;
    let yb: [f64; NY] = [0.0, 0.0, af / (1.0 + af), 1.0 / (1.0 + af), 0.0, 0.0];
    let nb = g.composition(600.0, rho_pt(&g, P_ATM, 600.0, &yb), &yb, &mut w).unwrap();
    assert_eq!(nb.iter().zip(&q).map(|(n, q)| n * q).sum::<f64>(), 0.0, "完全に燃えた気体の化学エネルギーが 0 でない");
    // 液体の低位発熱量（蒸気の値から蒸発潜熱を引く）が，設定の値（44 MJ/kg）に合う（熱勘定の基準の整合．利用者の指摘）
    let hu_l = hu_f - Injection::default().h_fg;
    println!("液体の低位発熱量：{hu_l:.9e} J/kg（設定 {:.9e}）", hi4_core::operating::H_U);
    assert!((hu_l - hi4_core::operating::H_U).abs() <= 1e-9 * hi4_core::operating::H_U, "液体の低位発熱量が設定の値と合わない");
}

fn fingerprint(s: &System) -> String {
    format!("{:?} {:?} {:?} {:?} {:?} {:?} {:?}", s.totals(), s.cylinder(0).state_now(), s.cylinder(0).last_cycle(), s.pipe(0).prim(3), s.pipe(1).prim(3), s.rotation_totals(), s.steps())
}

/// 切なら変わらない（判定 A．S-29 のテストの 5）：損失の内訳を入れた計算と切った計算で，系の状態とサイクルの記録がビットまで同じ．
#[test]
fn loss_breakdown_off_is_identical() {
    let (a, b) = std::thread::scope(|sc| {
        let h = sc.spawn(|| {
            let mut s = single(1.0, true, false);
            s.step(1.5 * CYCLE_T).unwrap();
            assert_eq!(s.loss_series().count(), 0);
            fingerprint(&s)
        });
        let mut s = single(1.0, true, true);
        s.step(1.5 * CYCLE_T).unwrap();
        assert_eq!(s.loss_series().count(), 1);
        (h.join().unwrap(), fingerprint(&s))
    });
    assert_eq!(a, b, "損失の内訳を入れると系の計算が変わる");
}

/// 設定と「無い」（S-29 のテストの 6）：燃料の無いサイクル（モータリング）で，効率が「無い」，内訳は有限．6 成分の気体か機関が無い系には入れられない．
#[test]
fn loss_breakdown_motoring_and_config() {
    let (r, _, _) = second_cycle(1.0, false);
    println!("モータリング：{r:?}");
    assert_eq!(r.e_fuel, 0.0);
    assert!(r.eta_comb.is_none() && r.eta_ig.is_none() && r.eta_ge.is_none() && r.eta_me.is_none(), "燃料の無いサイクルで効率が「無い」にならない");
    for x in [r.w_brake, r.w_fric, r.q_cyl, r.q_pipe, r.dh_sens, r.e_ub_f, r.e_ub_g, r.eps_res, r.w_ind, r.w_pump, r.de_stored] {
        assert!(x.is_finite());
    }
    assert!(r.w_ind < 0.0 && r.w_brake < 0.0, "モータリングの図示仕事と軸の仕事は負");
    // 保存はモータリングでも成り立つ
    judge_a("保存（モータリング）", r.eps_res - r.de_stored - (r.w_ind - r.w_brake - r.w_fric), 720.0 * 3.0 * 40.0, r.w_ind.abs() + r.dh_sens.abs() + r.q_cyl.abs());
    // 比熱が一定の気体の系，機関の無い系
    let cfg = PipeConfig::uniform(air(), 5, 0.3, 0.03);
    let init = vec![Prim { rho: 1.2, u: 0.0, p: P_ATM, y: y_air() }; 5];
    let atm = Link::Fixed(EndConfig { psi: 1.0, p0: P_ATM, t0: 300.0, y0: y_air() });
    let r = System::build(SystemParts { pipes: vec![(cfg, init)], links: vec![[atm, atm]], losses: true, ..Default::default() });
    assert!(r.is_err(), "6 成分の気体も機関も無い系に損失の内訳を入れられた");
}

/// 重い条件（`npm run verify:long`．S-29 のテストの 7）：4 気筒の過給の系（インタークーラあり）の 3 サイクル目で，K-133，K-137，保存．
#[test]
fn long_k133_k137_inline4_turbo() {
    use hi4_core::{IgnitionControl, Inline4, Intercooler, TurboSetup};
    let comb = Combustion { control: Some(IgnitionControl::default()), ..Default::default() };
    let c = CylinderConfig { name: "気筒".into(), geom: Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }, offset: 0.0, intake: valve(350.0, 0.009, 0.033), exhaust: valve(140.0, 0.009, 0.028), combustion: Some(comb), wall: Some(CylinderWall::default()), injection: Some(Injection { phi_target: Some(1.0), ..Default::default() }) };
    let mut e = Inline4::new(c, Y_AIR, Some(RealGas::default()));
    e.reactions = true;
    e.dynamics = Some(Dynamics::new(Dyno::Fixed));
    e.turbo = Some(TurboSetup { intercooler: Some(Intercooler::default()), ..TurboSetup::default() });
    e.losses = true;
    let mut s = e.build().unwrap();
    s.step(2.0 * CYCLE_T).unwrap();
    let w0: f64 = (0..4).map(|n| s.cylinder(n).work_total()).sum();
    let n0 = s.steps();
    s.step(CYCLE_T).unwrap();
    let w_cyl = (0..4).map(|n| s.cylinder(n).work_total()).sum::<f64>() - w0;
    let r = *s.loss_series().last().unwrap();
    show("4 気筒（過給）3 サイクル目", &r);
    println!("タービンの仕事 {:.2} J，過給機の軸の損失 {:.3} J", r.w_turb, r.w_ftc);
    let n_ops = (s.steps() - n0) as f64 * 3.0 * 400.0;
    judge_a("long K-133", r.w_pump + r.strokes[0] + r.strokes[3] - w_cyl, n_ops, w_cyl.abs() + r.strokes.iter().map(|x| x.abs()).sum::<f64>());
    let (a, b, c, d) = (r.eta_comb.unwrap(), r.eta_ig.unwrap(), r.eta_ge.unwrap(), r.eta_me.unwrap());
    judge_a("long K-137", a * b * c * d - r.w_brake / r.e_fuel, 16.0, 1.0);
    judge_a("long 保存", r.eps_res - r.de_stored - (r.w_ind - r.w_brake - r.w_fric), n_ops, r.e_fuel.abs() + r.dh_sens.abs() + r.q_cyl.abs() + r.w_ind.abs());
    assert!(r.w_turb > 0.0 && r.w_ftc > 0.0);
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

/// 測ること（S-29 の 1，2．予測として記録．判定しない．重いので手で走らせる）：4 気筒（NA と過給．3000 rpm と 2000 rpm，全負荷）と，
/// NA の部分負荷（2000 rpm，吸気の開口の比 0.2）の，16 サイクル目の内訳．
#[test]
#[ignore]
fn measure_loss_breakdown() {
    use hi4_core::{IgnitionControl, Inline4, TurboSetup};
    let cases: [(&str, f64, bool, f64); 5] = [("NA 3000 rpm 全負荷", 3000.0, false, 1.0), ("NA 2000 rpm 全負荷", 2000.0, false, 1.0), ("NA 2000 rpm 開口の比 0.2", 2000.0, false, 0.2), ("過給 3000 rpm 全負荷", 3000.0, true, 1.0), ("過給 2000 rpm 全負荷", 2000.0, true, 1.0)];
    std::thread::scope(|sc| {
        for (name, rpm, turbo, psi) in cases {
            sc.spawn(move || {
                let comb = Combustion { control: Some(IgnitionControl::default()), ..Default::default() };
                let c = CylinderConfig { name: "気筒".into(), geom: Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }, offset: 0.0, intake: valve(350.0, 0.009, 0.033), exhaust: valve(140.0, 0.009, 0.028), combustion: Some(comb), wall: Some(CylinderWall::default()), injection: Some(Injection { phi_target: Some(1.0), ..Default::default() }) };
                let mut e = Inline4::new(c, Y_AIR, Some(RealGas::default()));
                e.rpm = rpm;
                e.reactions = true;
                e.dynamics = Some(Dynamics::new(Dyno::Fixed));
                e.intake_psi = psi;
                e.losses = true;
                if turbo {
                    e.turbo = Some(TurboSetup::default());
                }
                let mut s = e.build().unwrap();
                let t0 = std::time::Instant::now();
                let period = 4.0 * PI / (rpm * PI / 30.0);
                for _ in 0..16 {
                    s.step(period).unwrap();
                }
                let r = *s.loss_series().last().unwrap();
                let pc = |x: f64| 100.0 * x / r.e_fuel;
                log_line(
                    "loss.txt",
                    &format!(
                        "{name}（16 サイクル目，{:.0} s）：E_f {:.1} J；軸 {:.2} %，摩擦 {:.2} %，過給機の軸 {:.2} %，筒内の壁 {:.2} %，管の壁 {:.2} %，排気の顕熱 {:.2} %，未燃（燃料）{:.2} %，未燃（気体）{:.2} %，ε_res {:+.3} %；ポンプ仕事 {:.2} %，タービンの仕事 {:.2} %；効率 燃焼 {:.4}，図示 {:.4}，ガス交換 {:.4}，機械 {:.4}",
                        t0.elapsed().as_secs_f64(),
                        r.e_fuel,
                        pc(r.w_brake),
                        pc(r.w_fric),
                        pc(r.w_ftc),
                        pc(r.q_cyl),
                        pc(r.q_pipe),
                        pc(r.dh_sens),
                        pc(r.e_ub_f),
                        pc(r.e_ub_g),
                        pc(r.eps_res),
                        pc(r.w_pump),
                        pc(r.w_turb),
                        r.eta_comb.unwrap_or(f64::NAN),
                        r.eta_ig.unwrap_or(f64::NAN),
                        r.eta_ge.unwrap_or(f64::NAN),
                        r.eta_me.unwrap_or(f64::NAN)
                    ),
                );
            });
        }
    });
    // 速さ：損失の内訳を入れたときと切ったときの 1 ステップの時間（速い系，2 サイクル）
    for on in [false, true] {
        let mut s = single(1.0, true, on);
        let t0 = std::time::Instant::now();
        s.step(2.0 * CYCLE_T).unwrap();
        log_line("loss.txt", &format!("速さ（1 気筒の速い系．損失の内訳 {on}）：1 ステップ {:.2} µs（{} ステップ）", t0.elapsed().as_secs_f64() / s.steps() as f64 * 1e6, s.steps()));
    }
}

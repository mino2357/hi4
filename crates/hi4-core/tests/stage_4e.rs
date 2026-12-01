//! 段階 4e の物理テスト（S-17：外部 EGR）．関数の名前は確かめることの番号（K-nn）か保存の検査で始める．

mod common;
use common::*;
use hi4_core::thermo::{RealGas, Warm};
use hi4_core::{CamPhase, Combustion, CylinderConfig, CylinderInit, CylinderWall, EgrProbe, EndConfig, Engine, Geometry, Heat, Inline4, Link, PipeConfig, Prim, System, SystemParts, Valve, VolumeConfig, VolumeInit, NY, Y_AIR};
use std::f64::consts::PI;

const CYCLE: f64 = 4.0 * PI;
const OMEGA: f64 = 3000.0 * PI / 30.0;
const P_ATM: f64 = 101_325.0;

fn geom() -> Geometry {
    Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }
}

fn valve(open_deg: f64, lmax: f64, d: f64) -> Valve {
    Valve { theta_o: open_deg.to_radians(), duration: 240f64.to_radians(), lmax, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) }
}

fn cylinder(comb: Option<Combustion>) -> CylinderConfig {
    CylinderConfig { name: "気筒".into(), geom: geom(), offset: 0.0, intake: valve(350.0, 0.009, 0.033), exhaust: valve(140.0, 0.009, 0.028), combustion: comb, wall: comb.map(|_| CylinderWall::default()), injection: None }
}

fn rho_pt(g: &RealGas, p: f64, t: f64, y: &[f64; NY]) -> f64 {
    let mut w = Warm::default();
    let mut rho = p / (g.r_air() * t);
    for _ in 0..60 {
        rho = p / (g.props(t, rho, y, &mut w).unwrap().r * t);
    }
    rho
}

/// EGR の管の番号（弁は右の端）．
const EGR: usize = 4;

/// 1 気筒と EGR の経路：管 0 吸気管（大気 → 容積 0），1 ランナ（容積 0 → 気筒），2 排気の枝管（気筒 → 容積 1），3 尾管（容積 1 → 大気），
/// 4 EGR の管（容積 1 → 容積 0．弁は右の端の開口の比 `psi`）．`real` なら 6 成分（燃焼と反応あり．気体は組成 `y`），`closed` なら大気の端を閉じる．
fn egr_system(psi: f64, real: bool, closed: bool, cooler: bool, y: [f64; NY]) -> System {
    let g = RealGas::default();
    let n = 14;
    let mk = |d: f64| {
        let mut c = PipeConfig::uniform(air(), n, 0.3, d);
        if real {
            c.real = Some(g.clone());
            c.reactions = true;
        }
        c
    };
    let rho = if real { rho_pt(&g, P_ATM, 300.0, &y) } else { P_ATM / (287.0 * 300.0) };
    let init = vec![Prim { rho, u: 0.0, p: P_ATM, y }; n];
    let atm = if closed { EndConfig::closed() } else { EndConfig { psi: 1.0, p0: P_ATM, t0: 300.0, y0: y } };
    let vol = |name: &str| (VolumeConfig { name: name.into(), volume: 0.5e-3, wall: None }, VolumeInit { p: P_ATM, t: 300.0, y });
    let v = |index: usize, psi: f64| Link::Volume { index, psi };
    let mut egr = mk(0.02);
    if cooler {
        egr.heat = Some(Heat { kh: 3.0, tw: 360.0 });
    }
    let mut en = Engine::new(3000.0);
    en.theta0 = PI;
    System::build(SystemParts {
        pipes: vec![(mk(0.04), init.clone()), (mk(0.04), init.clone()), (mk(0.04), init.clone()), (mk(0.04), init.clone()), (egr, init)],
        volumes: vec![vol("吸気側"), vol("排気側")],
        cylinders: vec![(cylinder(real.then(Combustion::default)), CylinderInit { p: P_ATM, t: 330.0, y, burned: None })],
        links: vec![[Link::Fixed(atm), v(0, 1.0)], [v(0, 1.0), Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, v(1, 1.0)], [v(1, 1.0), Link::Fixed(atm)], [v(1, 1.0), v(0, psi)]],
        engine: Some(en),
        real: real.then(|| g.clone()),
        reactions: real,
        egr_probe: Some(EgrProbe { pipe: EGR, left: false }),
        ..Default::default()
    })
    .unwrap()
}

fn run_cycles(s: &mut System, n: usize) {
    for _ in 0..n {
        s.step(CYCLE / OMEGA).unwrap();
    }
}

/// K-106（判定 A）：EGR の弁を閉じると，弁を通る質量流量の積算がちょうど 0 で，EGR 率がちょうど 0．運転の途中で弁を開いてから閉じた後のサイクルでも同じ．
/// 定義どおり（E-EG01）：弁を開いたサイクルの EGR 率が，管の側で積んだ端の出入りの比と丸めで合う．弁の窓口は範囲の外の値を弾き，何も変えない．
#[test]
fn k106_e_eg01_egr_rate() {
    let mut s = egr_system(0.0, false, false, false, Y_AIR);
    run_cycles(&mut s, 2);
    for r in s.egr_series() {
        assert!(r.m_egr == 0.0 && r.x_egr == Some(0.0), "K-106：弁を閉じているのに流れがある：{r:?}");
        assert!(r.m_in > 0.0);
    }
    // 弁の窓口：範囲の外と，容積につないでいない端は誤り．何も変わらない
    for bad in [-0.1, 1.5, f64::NAN, f64::INFINITY] {
        assert!(s.set_link_psi(EGR, false, bad).is_err(), "弁の窓口が {bad} を受け付けた");
        assert_eq!(s.link_psi(EGR, false), Some(0.0));
    }
    assert!(s.set_link_psi(0, true, 0.5).is_err() && s.set_link_psi(99, true, 0.5).is_err(), "容積につないでいない端を受け付けた");
    // 開く：管の側の積算（端から管へ入った質量）と比べる
    s.set_link_psi(EGR, false, 0.5).unwrap();
    let (e0, r0) = (s.pipe(EGR).end_inflow(false)[0], s.pipe(1).end_inflow(false)[0]);
    run_cycles(&mut s, 1);
    let (m_egr, m_in) = (-(s.pipe(EGR).end_inflow(false)[0] - e0), -(s.pipe(1).end_inflow(false)[0] - r0));
    let r = *s.egr_series().last().unwrap();
    println!("K-106 弁を開いたサイクル：EGR 率 {:?}，弁を通った質量 {:.6e} kg（管の側 {:.6e}），吸気弁を通った質量 {:.6e} kg（管の側 {:.6e}）", r.x_egr, r.m_egr, m_egr, r.m_in, m_in);
    assert!(r.m_egr != 0.0, "弁を開いたのに流れが無い");
    let n_ops = s.steps() as f64 * 3.0 * 4.0;
    judge_a("E-EG01 弁を通った質量", r.m_egr - m_egr, n_ops, m_in.abs());
    judge_a("E-EG01 吸気弁を通った質量", r.m_in - m_in, n_ops, m_in.abs());
    judge_a("E-EG01 EGR 率", r.x_egr.unwrap() - m_egr / m_in, n_ops, 1.0);
    // 閉じた後のサイクル
    s.set_link_psi(EGR, false, 0.0).unwrap();
    run_cycles(&mut s, 2);
    for r in s.egr_series().skip(3) {
        assert!(r.m_egr == 0.0 && r.x_egr == Some(0.0), "K-106：閉じた後のサイクルに流れがある：{r:?}");
    }
    assert_eq!(s.egr_series().count(), 5);
}

/// K-106（4 気筒の標準の系）：EGR の経路を足した系が組め，弁を閉じた 1 サイクルで EGR 率がちょうど 0．経路を足さない系には記録が無い．
#[test]
fn k106_e_eg01_inline4_closed_valve() {
    let cyl = cylinder(None);
    let mut e = Inline4::new(cyl.clone(), Y_AIR, None);
    e.egr = Some(hi4_core::Egr::default());
    let mut s = e.build().unwrap();
    run_cycles(&mut s, 1);
    let r = *s.egr_series().last().unwrap();
    assert!(r.m_egr == 0.0 && r.x_egr == Some(0.0), "K-106：4 気筒で弁を閉じているのに流れがある：{r:?}");
    assert_eq!(s.link_psi(Inline4::PIPE_EGR, false), Some(0.0));
    let s2 = Inline4::new(cyl, Y_AIR, None).build().unwrap();
    assert_eq!(s2.egr_series().count(), 0);
}

/// 保存（判定 A）：EGR の経路を開いた閉じた系（1 気筒，6 成分，燃焼あり，冷却器あり）の 1 サイクルで，質量と元素が変わらず，
/// 全エネルギーの変化が −W − Q_w ＋ 管の壁から入った熱（冷却器の分）に合う．
#[test]
fn conservation_egr_loop() {
    let g = RealGas::default();
    let f = 1.0 / (g.af_st() + 1.0);
    let y = [1.0 - f, f, 0.0, 0.0, 0.0, 0.0];
    let mut s = egr_system(0.5, true, true, true, y);
    let a = s.totals();
    let (w0, q0) = (s.cylinder(0).work_total(), s.cylinder(0).heat_total());
    run_cycles(&mut s, 1);
    let b = s.totals();
    let (work, heat) = (s.cylinder(0).work_total() - w0, s.cylinder(0).heat_total() - q0);
    let q_pipe: f64 = (0..5).map(|i| s.pipe(i).wall_heat_total()).sum();
    let r = *s.egr_series().last().unwrap();
    println!("保存（EGR）：仕事 {work:.3} J，筒内の壁への熱 {heat:.3} J，冷却器の壁から入った熱 {q_pipe:.3} J，EGR 率 {:?}，η_b {:.4}", r.x_egr, s.cylinder(0).burn_state().eta_b);
    assert!(s.cylinder(0).burn_state().eta_b > 0.9 && r.m_egr != 0.0 && q_pipe != 0.0, "燃えていないか，EGR の流れか冷却器の熱が無い");
    let elem = |t: &[f64; 8]| g.elements(&[t[2], 0.0, t[4], t[5] + t[3], t[6], t[7]]).0;
    let n_ops = s.steps() as f64 * 3.0 * 120.0;
    judge_a("保存（EGR の系の質量）", b[0] - a[0], n_ops, a[0]);
    judge_a("保存（EGR の系の全エネルギー ＋ 仕事 ＋ 筒内の壁の熱 − 冷却器の熱）", b[1] - a[1] + work + heat - q_pipe, n_ops, a[1].abs() * 20.0 + work.abs() * 1e3);
    let (ea, eb) = (elem(&a), elem(&b));
    for i in 0..4 {
        judge_a(&format!("保存（EGR の系の元素 {i}）"), eb[i] - ea[i], n_ops, ea[i].abs().max(1e-300));
    }
}

/// 測ること（S-17 の 1〜4．予測として記録．判定しない）：4 気筒（3000 rpm，直噴 φ 1，ノックの制御あり）の，吸気の入口の絞りと EGR の弁の開口の比に対する
/// EGR 率，気筒ごとの x_b,IVC，サージタンクの温度，IMEP，点火時期，層流燃焼速度，失火．冷却器の有無．1 サイクルの時間．
#[test]
#[ignore]
fn measure_egr() {
    use hi4_core::{Dynamics, Dyno, Egr, IgnitionControl, Injection, OpPoint};
    let cases: Vec<(f64, f64, bool)> = vec![(0.1, 0.0, true), (0.1, 0.2, true), (0.1, 0.5, true), (0.1, 1.0, true), (0.1, 0.5, false), (1.0, 0.0, true), (1.0, 0.5, true), (1.0, 1.0, true)];
    std::thread::scope(|sc| {
        let hs: Vec<_> = cases
            .into_iter()
            .map(|(psi_in, psi_egr, cooler)| {
                sc.spawn(move || {
                    let build = |p: &OpPoint| {
                        let comb = Combustion { control: Some(IgnitionControl::default()), ..Default::default() };
                        let mut c = cylinder(Some(comb));
                        c.injection = Some(Injection { phi_target: Some(1.0), ..Default::default() });
                        let mut e = Inline4::new(c, Y_AIR, Some(RealGas::default()));
                        e.reactions = true;
                        e.rpm = p.rpm;
                        e.intake_psi = p.load;
                        e.dynamics = Some(Dynamics::new(Dyno::Fixed));
                        e.egr = Some(Egr { psi: psi_egr, cooler: if cooler { Egr::default().cooler } else { None }, ..Default::default() });
                        e.build()
                    };
                    let t0 = std::time::Instant::now();
                    let mut s = build(&OpPoint { rpm: 3000.0, load: psi_in }).unwrap();
                    let mut n = 0;
                    let mut err = String::new();
                    for _ in 0..14 {
                        if let Err(e) = s.step(CYCLE / OMEGA) {
                            err = format!("，止まった {e:?}");
                            break;
                        }
                        n += 1;
                    }
                    let sec = t0.elapsed().as_secs_f64();
                    let rec: Vec<_> = (0..4).filter_map(|k| s.cylinder(k).last_cycle()).collect();
                    let f = |v: Vec<f64>, d: usize| v.iter().map(|x| format!("{x:.d$}")).collect::<Vec<_>>().join(" ");
                    let egr = s.egr_series().last().copied();
                    let tank = s.volume_state(0);
                    format!(
                        "入口 ψ {psi_in}，EGR の弁 ψ {psi_egr}，冷却器 {cooler}：{n} サイクル（1 サイクル {:.1} s）{err}，EGR 率 {:?}，x_b,IVC [{}]，サージタンク {:.1} K，{:.1} kPa，IMEP [{}] MPa，点火 [{}]°，S_L [{}] m/s，失火 {:?}，体積効率 [{}]，EGR の管の出口 {:.1} K",
                        sec / n.max(1) as f64,
                        egr.and_then(|r| r.x_egr).map(|x| (x * 1e4).round() / 1e4),
                        f(rec.iter().map(|r| r.xb_ivc).collect(), 4),
                        tank.t,
                        tank.p / 1e3,
                        f(rec.iter().map(|r| r.imep / 1e6).collect(), 3),
                        f(rec.iter().map(|r| r.theta_ign.to_degrees()).collect(), 1),
                        f(rec.iter().map(|r| r.s_l).collect(), 3),
                        rec.iter().map(|r| r.misfire || r.late).collect::<Vec<_>>(),
                        f(rec.iter().map(|r| r.eta_v_atm).collect(), 3),
                        { let p = s.pipe(Inline4::PIPE_EGR); p.temperature(p.n() - 1) }
                    )
                })
            })
            .collect();
        for h in hs {
            println!("{}", h.join().unwrap());
        }
    });
}

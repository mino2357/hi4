//! 段階 5e の物理テスト（S-24：twin-scroll）．合否は保存で判定する（R-29）．

mod common;
use common::*;
use hi4_core::thermo::RealGas;
use hi4_core::turbo::{twin_eval, CommonSpace, ScrollIn, Side};
use hi4_core::{Gas, System, SystemParts, Turbine, TurbineConfig, VolumeConfig, VolumeInit, Y_AIR};
use std::f64::consts::PI;

fn rpm(n: f64) -> f64 {
    n * PI / 30.0
}

fn vol(name: &str, v: f64, p: f64, t: f64) -> (VolumeConfig, VolumeInit) {
    (VolumeConfig { name: name.into(), volume: v, wall: None }, VolumeInit { p, t, y: Y_AIR })
}

fn twin_system(real: bool) -> System {
    System::build(SystemParts {
        volumes: vec![vol("スクロール 1", 1e-3, 250e3, 1100.0), vol("スクロール 2", 1e-3, 130e3, 900.0), vol("出口", 3e-3, 100e3, 800.0)],
        turbines: vec![Turbine { inlet: 0, inlet2: Some(1), outlet: 2, cfg: TurbineConfig::default(), omega: rpm(150e3) }],
        real: real.then(RealGas::default),
        ..Default::default()
    })
    .unwrap()
}

/// 保存（判定 A．S-24 のテストの 1）と干渉（テストの 3）：閉じた系（スクロール 1 は 250 kPa・1100 K，スクロール 2 は 130 kPa・900 K，出口 100 kPa．6 成分の気体）で，
/// 圧力の低いスクロール 2 へ干渉の逆流が起き，状態が有限，仕事率が 0 以上で，質量，元素が変わらず，全エネルギーの変化が −∫P_t dt に合う．
#[test]
fn conservation_twin_scroll_interference() {
    let g = RealGas::default();
    let mut s = twin_system(true);
    let a = s.totals();
    let (mut rev, mut n_rev, mut iters, mut n_bracket) = (0.0f64, 0, 0usize, 0);
    let n = 2000;
    for _ in 0..n {
        s.step(1e-5).unwrap();
        let st = s.turbine_state(0);
        let ev = st.twin.unwrap();
        assert!(ev.m1.is_finite() && ev.m2.is_finite() && st.power >= 0.0 && st.power.is_finite(), "状態が有限でないか仕事率が負");
        if ev.m2 < 0.0 {
            rev += -ev.m2 * 1e-5;
            n_rev += 1;
        }
        iters = iters.max(ev.iters.min(50));
        n_bracket += (ev.iters > 50) as usize;
    }
    let b = s.totals();
    let w = s.turbine_work();
    println!("干渉：スクロール 2 への逆流 {n_rev} ステップ，約 {:.3e} kg，共通の空間の反復の最大 {iters} 回（挟み込みに切り替えた評価 {n_bracket} 回），∫P_t dt {w:.3} J；圧力 {:.1}/{:.1}/{:.1} kPa", rev, s.volume_state(0).p / 1e3, s.volume_state(1).p / 1e3, s.volume_state(2).p / 1e3);
    assert!(n_rev > 0 && rev > 0.0, "干渉の逆流が起きていない");
    let n_ops = n as f64 * 3.0 * 50.0;
    judge_a("保存（twin の質量）", b[0] - a[0], n_ops, a[0]);
    judge_a("保存（twin のエネルギー + ∫P_t dt）", (b[1] - a[1]) + w, n_ops, a[1].abs() + w);
    for k in 2..8 {
        judge_a(&format!("保存（twin の成分 {k}）"), b[k] - a[k], n_ops, a[0]);
    }
    let elem = |t: &[f64; 8]| g.elements(&[t[2], t[3], t[4], t[5], t[6], t[7]]).0;
    let (ea, eb) = (elem(&a), elem(&b));
    for k in 0..4 {
        judge_a(&format!("保存（twin の元素 {k}）"), eb[k] - ea[k], n_ops, ea.iter().cloned().fold(0.0, f64::max));
    }
}

/// single-scroll との一致（判定 A．S-24 のテストの 2）：2 つのスクロールの入口の容積を同じ状態（体積は半分ずつ）にした twin-scroll の系と，
/// それを合わせた 1 つの容積の single-scroll の系で，流量，仕事率，容積の状態の時間変化が丸めの大きさで合う（比熱が一定の気体）．
#[test]
fn conservation_twin_equals_single() {
    let mk = |twin: bool| {
        let mut v = vec![vol("入口", if twin { 1e-3 } else { 2e-3 }, 220e3, 1000.0), vol("出口", 3e-3, 100e3, 800.0)];
        if twin {
            v.push(vol("入口 2", 1e-3, 220e3, 1000.0));
        }
        System::build(SystemParts { volumes: v, turbines: vec![Turbine { inlet: 0, inlet2: twin.then_some(2), outlet: 1, cfg: TurbineConfig::default(), omega: rpm(150e3) }], ..Default::default() }).unwrap()
    };
    let (mut a, mut b) = (mk(false), mk(true));
    // 入口と出口の圧力がそろう前（1 ms）で比べる
    for _ in 0..100 {
        a.step(1e-5).unwrap();
        b.step(1e-5).unwrap();
    }
    let (sa, sb) = (a.turbine_state(0), b.turbine_state(0));
    println!("single と twin：流量 {:.12e} / {:.12e}，仕事率 {:.10} / {:.10} W，入口 {:.6} / {:.6} kPa，出口 {:.6} / {:.6} kPa", sa.mdot, sb.mdot, sa.power, sb.power, a.volume_state(0).p / 1e3, b.volume_state(0).p / 1e3, a.volume_state(1).p / 1e3, b.volume_state(1).p / 1e3);
    assert!(sa.mdot > 0.0 && sa.power > 0.0, "順流でない");
    let n_ops = 100.0 * 3.0 * 2000.0;
    judge_a("twin と single の流量", sb.mdot - sa.mdot, n_ops, sa.mdot);
    judge_a("twin と single の仕事率", sb.power - sa.power, n_ops, sa.power);
    judge_a("twin と single の入口の圧力", b.volume_state(0).p - a.volume_state(0).p, n_ops, a.volume_state(0).p);
    judge_a("twin と single の出口の圧力", b.volume_state(1).p - a.volume_state(1).p, n_ops, a.volume_state(1).p);
    judge_a("twin と single の ∫P_t dt", b.turbine_work() - a.turbine_work(), n_ops, a.turbine_work());
}

fn scroll(g: &Gas, p: f64, t: f64) -> ScrollIn {
    ScrollIn { side: Side { p, t, r: g.r, gamma: g.gamma }, h: g.cp() * t, y: Y_AIR, n: [0.0; 10], nf: 0.0 }
}

/// E-W05 の決まり（判定 A．S-24 のテストの 4）：入る流れが無いとき（圧力がそろう），共通の空間は前の値のまま．
/// 翼車が逆流（ṁ_r ≤ 0）のときは，スクロール 1 が p_1 > p_4 でも仕事率とトルクが 0（S-24 の手順 4．利用者の指摘）．
#[test]
fn conservation_twin_ew05_rules() {
    let g = Gas::air();
    let c = TurbineConfig::default();
    let temp = |h: f64, _: &[f64; 10], _: f64| Ok(h / g.cp());
    let drop = |s: &ScrollIn| hi4_core::turbo::isentropic_drop(s.side.t, s.side.p, 110e3, &g, None);
    let prev = CommonSpace { h: 1.23e6, t: 1224.0, y: Y_AIR, n: [0.0; 10], nf: 0.0 };
    let (s1, s2, so) = (scroll(&g, 110e3, 900.0), scroll(&g, 110e3, 700.0), scroll(&g, 110e3, 800.0));
    let ev = twin_eval(&c, rpm(150e3), [&s1, &s2, &so], &prev, temp, drop).unwrap();
    assert_eq!((ev.m1, ev.m2, ev.mr), (0.0, 0.0, 0.0));
    assert_eq!(ev.cs, prev, "E-W05：入る流れが無いのに共通の空間が変わった");
    // 翼車が逆流：スクロール 1 は出口より高いが，スクロール 2 が低く，翼車も逆流する圧力の組（出口から共通の空間へ）
    // 周速は，スクロール 1 の落差に対して効率が正になる大きさ（30 000 rpm．速度比 0.7）にする（効率が 0 の組では仕事率の扱いを確かめられない）
    let (s1, s2, so) = (scroll(&g, 112e3, 1000.0), scroll(&g, 60e3, 700.0), scroll(&g, 110e3, 800.0));
    let ev = twin_eval(&c, rpm(30e3), [&s1, &s2, &so], &prev, temp, drop).unwrap();
    let (_, eta1) = hi4_core::turbo::turbine_efficiency(&c, 0.5 * c.d_t * rpm(30e3), ev.dh1);
    assert!(eta1 > 0.0, "スクロール 1 の効率が正でない組");
    println!("翼車の逆流：ṁ1 {:.4}，ṁ2 {:.4}，ṁr {:.4}，落差 {:.0}/{:.0} J/kg，仕事率 {}，トルク {}", ev.m1, ev.m2, ev.mr, ev.dh1, ev.dh2, ev.power, ev.torque);
    assert!(ev.mr < 0.0 && ev.m1 > 0.0 && ev.dh1 > 0.0, "翼車が逆流する組になっていない");
    assert_eq!((ev.power, ev.torque), (0.0, 0.0), "翼車が逆流なのに仕事率かトルクが 0 でない");
}


fn inline4_twin() -> hi4_core::Inline4 {
    use hi4_core::{CamPhase, Combustion, CylinderConfig, CylinderWall, Dynamics, Dyno, Geometry, IgnitionControl, Inline4, Injection, TurboSetup, Valve};
    let valve = |o: f64, l: f64, d: f64| Valve { theta_o: o.to_radians(), duration: 240f64.to_radians(), lmax: l, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) };
    let comb = Combustion { control: Some(IgnitionControl::default()), ..Default::default() };
    let c = CylinderConfig { name: "気筒".into(), geom: Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }, offset: 0.0, intake: valve(350.0, 0.009, 0.033), exhaust: valve(140.0, 0.009, 0.028), combustion: Some(comb), wall: Some(CylinderWall::default()), injection: Some(Injection { phi_target: Some(1.0), ..Default::default() }) };
    let mut e = Inline4::new(c, Y_AIR, Some(RealGas::default()));
    e.reactions = true;
    e.dynamics = Some(Dynamics::new(Dyno::Fixed));
    e.turbo = Some(TurboSetup { twin: true, ..TurboSetup::default() });
    e
}

/// 4 気筒の組み込みの保存（判定 A．S-24 のテストの 5）：4 気筒の過給の系（twin-scroll）の大気の端を閉じ，気筒 1 が燃える 100° の間で，
/// 質量と元素が変わらず，全エネルギーの変化と軸の仕事の和が −W − Q_w − (1 − η_m)∫P_t dt に合う．
#[test]
fn conservation_inline4_twin_scroll() {
    let g = RealGas::default();
    let mut e = inline4_twin();
    e.closed_ends = true;
    e.theta0 = (-30f64).to_radians() + 4.0 * PI;
    let (pb, vb) = e.twin_indices().unwrap();
    let mut s = e.build().unwrap();
    assert!(s.turbine_state(0).twin.is_some(), "twin-scroll になっていない");
    let a = s.totals();
    let w0: f64 = (0..4).map(|n| s.cylinder(n).work_total()).sum();
    let q0: f64 = (0..4).map(|n| s.cylinder(n).heat_total()).sum();
    s.step(100f64.to_radians() / (3000.0 * PI / 30.0)).unwrap();
    let b = s.totals();
    let work: f64 = (0..4).map(|n| s.cylinder(n).work_total()).sum::<f64>() - w0;
    let heat: f64 = (0..4).map(|n| s.cylinder(n).heat_total()).sum::<f64>() - q0;
    let (ws, wt) = (s.shaft_work(), s.turbine_work());
    let ev = s.turbine_state(0).twin.unwrap();
    println!("保存（4 気筒 twin）：仕事 {work:.3} J，壁への熱 {heat:.3} J，軸の仕事 {ws:.4} J，∫P_t dt {wt:.4} J；スクロール 1・2 の入口 {:.1}/{:.1} kPa（管 {pb}，容積 {vb}），ṁ1 {:.4}，ṁ2 {:.4}，ṁr {:.4}", s.volume_state(3).p / 1e3, s.volume_state(vb).p / 1e3, ev.m1, ev.m2, ev.mr);
    let n_ops = s.steps() as f64 * 3.0 * 200.0;
    judge_a("保存（4 気筒 twin の質量）", b[0] - a[0], n_ops, a[0]);
    judge_a("保存（4 気筒 twin のエネルギー）", (b[1] - a[1]) + ws + work + heat + (1.0 - 0.95) * wt, n_ops, a[1].abs() + work.abs() + heat.abs());
    let elem = |t: &[f64; 8]| g.elements(&[t[2], 0.0, t[4], t[5] + t[3], t[6], t[7]]).0;
    let (ea, eb) = (elem(&a), elem(&b));
    for k in 0..4 {
        judge_a(&format!("保存（4 気筒 twin の元素 {k}）"), eb[k] - ea[k], n_ops, ea.iter().cloned().fold(0.0, f64::max));
    }
}

/// 設定の誤り（S-24 のテストの 6）．
#[test]
fn conservation_twin_config_errors() {
    let ok = |i1: usize, i2: usize, o: usize| {
        System::build(SystemParts { volumes: vec![vol("a", 1e-3, 2e5, 900.0), vol("b", 1e-3, 2e5, 900.0), vol("c", 1e-3, 1e5, 800.0)], turbines: vec![Turbine { inlet: i1, inlet2: Some(i2), outlet: o, cfg: TurbineConfig::default(), omega: 1000.0 }], ..Default::default() }).is_ok()
    };
    assert!(ok(0, 1, 2));
    assert!(!ok(0, 0, 2) && !ok(0, 2, 2) && !ok(0, 7, 2));
    let mut e = inline4_twin();
    e.egr = Some(hi4_core::Egr::default());
    assert!(e.build().is_err(), "twin-scroll と EGR の組み合わせを通した");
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

/// 測ること（S-24 の 1．予測として記録．判定しない．重いので手で走らせる）：4 気筒（全負荷，目標 150 kPa）で twin-scroll と single-scroll の 10 サイクル．
#[test]
#[ignore]
fn measure_twin_inline4() {
    std::thread::scope(|sc| {
        for rpm_e in [3000.0, 2000.0] {
            for twin in [true, false] {
                sc.spawn(move || {
                    let mut e = inline4_twin();
                    e.rpm = rpm_e;
                    e.turbo.as_mut().unwrap().twin = twin;
                    let mut s = e.build().unwrap();
                    let t0 = std::time::Instant::now();
                    for k in 1..=10 {
                        s.step(4.0 * PI / (rpm_e * PI / 30.0)).unwrap();
                        let b = s.boost_series().last().copied();
                        let tw = s.twin_series(0).last().copied();
                        let rec: Vec<_> = (0..4).filter_map(|n| s.cylinder(n).last_cycle()).collect();
                        let f = |v: Vec<f64>, d: usize| v.iter().map(|x| format!("{x:.d$}")).collect::<Vec<_>>().join(" ");
                        log_line(
                            "twin.txt",
                            &format!(
                                "{rpm_e} rpm twin {twin} サイクル {k}（{:.0} s）：過給圧 {:.2} kPa，{:.1} krpm；逆流した質量 {:?}，流れた質量 {:?}；x_b,IVC [{}]，体積効率 [{}]，IMEP [{}] MPa",
                                t0.elapsed().as_secs_f64(),
                                b.map_or(f64::NAN, |b| b.p_boost / 1e3),
                                b.map_or(f64::NAN, |b| b.omega * 30.0 / PI / 1e3),
                                tw.map(|t| [t.rev[0] * 1e6, t.rev[1] * 1e6]),
                                tw.map(|t| [t.fwd[0] * 1e6, t.fwd[1] * 1e6]),
                                f(rec.iter().map(|r| r.xb_ivc).collect(), 4),
                                f(rec.iter().map(|r| r.eta_v_atm).collect(), 3),
                                f(rec.iter().map(|r| r.imep / 1e6).collect(), 3)
                            ),
                        );
                    }
                });
            }
        }
    });
}

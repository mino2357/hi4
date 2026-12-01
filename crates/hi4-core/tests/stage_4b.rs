//! 段階 4b の物理テスト（S-14：回転系と動力計）．関数の名前は確かめることの番号（K-nn）か保存の検査で始める（長い試験は long_）．

mod common;
use common::*;
use hi4_core::thermo::RealGas;
use hi4_core::{CamPhase, Combustion, CylinderConfig, CylinderInit, CylinderWall, Dynamics, Dyno, Engine, Geometry, Inline4, System, SystemParts, Valve, NY};
use std::f64::consts::PI;

const CYCLE: f64 = 4.0 * PI;

fn geom() -> Geometry {
    Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }
}

fn valve(open_deg: f64, lmax: f64, d: f64) -> Valve {
    Valve { theta_o: open_deg.to_radians(), duration: 240f64.to_radians(), lmax, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) }
}

fn cylinder(comb: Option<Combustion>, lift: f64) -> CylinderConfig {
    CylinderConfig { name: "気筒".into(), geom: geom(), offset: 0.0, intake: valve(350.0, lift, 0.033), exhaust: valve(140.0, lift, 0.028), combustion: comb, wall: comb.map(|_| CylinderWall::default()), injection: None }
}

fn premixed(phi: f64) -> [f64; NY] {
    let g = RealGas::default();
    let f = phi / (g.af_st() + phi);
    [1.0 - f, f, 0.0, 0.0, 0.0, 0.0]
}

/// 速く落ち着く動力計のゲイン（固有角振動数 30 rad/s，減衰比 1．慣性 0.17 kg·m²）．
fn stiff_speed(rpm: f64) -> Dyno {
    let (i, wn) = (0.17, 30.0);
    Dyno::Speed { rpm, kp: 2.0 * i * wn, ki: i * wn * wn }
}

/// 弁を閉じた 1 気筒（燃焼なし，比熱が一定の気体，管なし）．
fn closed_single(rpm: f64, dynamics: Option<Dynamics>, theta0: f64) -> System {
    let mut en = Engine::new(rpm);
    en.theta0 = theta0;
    en.dynamics = dynamics;
    System::build(SystemParts { cylinders: vec![(cylinder(None, 0.0), CylinderInit { p: 101_325.0, t: 300.0, y: hi4_core::Y_AIR, burned: None })], engine: Some(en), gas: Some(air()), ..Default::default() }).unwrap()
}

/// 1 気筒と吸排気の管（各 0.3 m，15 セル．端は大気．燃焼なし，比熱が一定の気体）．
fn single_with_pipes(rpm: f64, d: Dynamics) -> System {
    use hi4_core::{EndConfig, Link, PipeConfig, Prim};
    let n = 15;
    let mk = || PipeConfig::uniform(air(), n, 0.3, 0.04);
    let init = vec![Prim { rho: 101_325.0 / (287.0 * 300.0), u: 0.0, p: 101_325.0, y: hi4_core::Y_AIR }; n];
    let atm = Link::Fixed(EndConfig { psi: 1.0, p0: 101_325.0, t0: 300.0, y0: hi4_core::Y_AIR });
    let mut en = Engine::new(rpm);
    en.theta0 = PI;
    en.dynamics = Some(d);
    System::build(SystemParts {
        pipes: vec![(mk(), init.clone()), (mk(), init)],
        cylinders: vec![(cylinder(None, 0.009), CylinderInit { p: 101_325.0, t: 300.0, y: hi4_core::Y_AIR, burned: None })],
        links: vec![[atm, Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, atm]],
        engine: Some(en),
        ..Default::default()
    })
    .unwrap()
}

/// K-95（判定 A）：4 気筒（モータリング，回転数が自由で動力計が保つ）の 1 サイクルで，段の重みで積んだ ∮T_g dθ が，気筒ごとの ∮(p_n − p_cc) dV_n の和と丸めで合う
/// （p_cc = 0 にして，気筒の仕事 ∮p dV の積算と比べる）．
#[test]
fn k95_e_d04_gas_torque() {
    let mut e = Inline4::new(cylinder(None, 0.009), premixed(1.0), None);
    let mut d = Dynamics::new(stiff_speed(3000.0));
    d.p_cc = 0.0;
    e.dynamics = Some(d);
    let mut s = e.build().unwrap();
    let w0: f64 = (0..4).map(|n| s.cylinder(n).work_total()).sum();
    let g0 = s.rotation_totals()[1];
    s.step(CYCLE / (3000.0 * PI / 30.0)).unwrap();
    let w: f64 = (0..4).map(|n| s.cylinder(n).work_total()).sum::<f64>() - w0;
    let g = s.rotation_totals()[1] - g0;
    println!("K-95：∮T_g dθ {g:.9} J，∑∮p dV {w:.9} J");
    judge_a("K-95 ∮T_g dθ と ∑∮(p − p_cc) dV", g - w, s.steps() as f64 * 3.0 * 8.0, w.abs().max(1.0) * 10.0);
}

/// K-96（判定 A）：角速度が一定のとき，1 気筒の慣性のトルク −m x'' x' ω² の 1 回転の積分が 0．等間隔の 4 気筒の和の回転の 1 次の成分が 0．
#[test]
fn k96_e_d05_inertia_torque() {
    let g = geom();
    let (m, w) = (0.5, 3000.0 * PI / 30.0);
    let n = 3600;
    let t_in = |th: f64| {
        let (x1, x2) = g.piston_derivs(th);
        -m * x2 * x1 * w * w
    };
    let (mut sum, mut amax) = (0.0, 0.0_f64);
    for k in 0..n {
        let th = 2.0 * PI * k as f64 / n as f64;
        sum += t_in(th);
        amax = amax.max(t_in(th).abs());
    }
    judge_a("K-96 1 気筒の 1 回転の積分", sum / n as f64, n as f64, amax);
    // 4 気筒（位相 0，540，180，360°）の和の回転の 1 次の成分
    let off = hi4_core::firing_offsets([1, 3, 4, 2]).unwrap();
    let (mut a1, mut b1, mut single) = (0.0, 0.0, 0.0);
    for k in 0..n {
        let th = 2.0 * PI * k as f64 / n as f64;
        let tot: f64 = off.iter().map(|o| t_in(th - o)).sum();
        a1 += tot * th.cos();
        b1 += tot * th.sin();
        single += t_in(th) * th.cos();
    }
    println!("K-96：4 気筒の 1 次の成分 {:.3e}，{:.3e}（1 気筒 {:.3e}）", a1 / n as f64, b1 / n as f64, single / n as f64);
    judge_a("K-96 4 気筒の 1 次の成分（cos）", a1 / n as f64, 4.0 * n as f64, amax);
    judge_a("K-96 4 気筒の 1 次の成分（sin）", b1 / n as f64, 4.0 * n as f64, amax);
}

/// K-97（判定 A）：回転数を一定に保つ運転で，角速度が与えた値のままで，t = 4π/ω のクランク角が θ0 + 4π．
#[test]
fn k97_e_d01_e_d02_constant_speed() {
    let w = 3000.0 * PI / 30.0;
    let mut s = closed_single(3000.0, None, PI);
    s.step(CYCLE / w).unwrap();
    assert_eq!(s.omega(), w, "K-97：回転数が変わった");
    judge_a("K-97 1 サイクルのクランク角", s.theta() - (PI + CYCLE), s.steps() as f64 * 4.0, PI + CYCLE);
}

/// K-98（判定 C dN_dyno．速い試験）：1 気筒（燃焼なし，比熱が一定の気体，管あり）を，回転数が自由で動力計が 3000 rpm に保つ．周期定常の 1 サイクルの平均の回転数が目標に 1e-3 の幅で入る．
#[test]
fn k98_e_d07_speed_control() {
    let mut s = single_with_pipes(2900.0, Dynamics::new(stiff_speed(3000.0)));
    let w = 3000.0 * PI / 30.0;
    for _ in 0..10 {
        s.step(CYCLE / w).unwrap();
    }
    let r: Vec<_> = s.cylinder(0).cycle_series().map(|x| x.rpm_mean).collect();
    println!("K-98：サイクルの平均の回転数 {:?}", r.iter().map(|x| format!("{x:.3}")).collect::<Vec<_>>());
    let last = *r.last().unwrap();
    assert!((last - 3000.0).abs() <= 1e-3 * 3000.0, "K-98：平均の回転数 {last} が目標に入らない");
}

/// K-99：回転数が自由で，燃焼なし，動力計のトルク 0 の 1 気筒が，摩擦と圧縮で止まり（ω が 0 を通る），その後も 0.2 s の間，状態が有限のまま．
#[test]
fn k99_e_d03_stop() {
    let mut d = Dynamics::new(Dyno::Torque(0.0));
    d.inertia = 0.01;
    let mut s = closed_single(300.0, Some(d), 0.75 * CYCLE);
    let (mut crossed, mut t_cross) = (false, 0.0);
    let mut wmin = f64::INFINITY;
    while !crossed || s.time() < t_cross + 0.2 {
        s.step_once(1e-4).unwrap();
        let w = s.omega();
        wmin = wmin.min(w);
        if !crossed && w <= 0.0 {
            crossed = true;
            t_cross = s.time();
        }
        let st = s.cylinder(0).state_now();
        assert!(w.is_finite() && s.theta().is_finite() && st.p.is_finite() && st.p > 0.0 && st.t_u > 0.0, "K-99：状態が有限でない（t {}）", s.time());
        assert!(s.time() < 5.0, "K-99：止まらない");
    }
    println!("K-99：ω が 0 を通った時刻 {t_cross:.4} s，その後 0.2 s の後の ω {:.4} rad/s，θ {:.2}°，ω の最小 {wmin:.3}", s.omega(), s.theta().to_degrees());
}

/// 保存（回転の側．判定 B）：弁を閉じた 1 気筒（燃焼なし），回転数が自由で動力計のトルク 0 のとき，運動エネルギー（回転と往復質量）の変化が，
/// 段の重みで積んだ ∫(T_g − T_f − T_L) ω dt に，刻みを半分にすると 3 次で収束する．気体の側は全エネルギーの変化が −W（判定 A）．
#[test]
fn conservation_rotation() {
    let d = Dynamics::new(Dyno::Torque(5.0));
    let t_end: f64 = 0.02;
    let e: [f64; 3] = [2e-5, 1e-5, 5e-6].map(|dt| {
        let mut s = closed_single(1500.0, Some(d), 0.9 * CYCLE);
        let (ke0, r0, u0, w0) = (s.kinetic_energy(), s.rotation_totals(), s.cylinder(0).totals().1, s.cylinder(0).work_total());
        let n = (t_end / dt).round() as usize;
        for _ in 0..n {
            s.step_once(dt).unwrap();
        }
        let (ke, r, u, w) = (s.kinetic_energy(), s.rotation_totals(), s.cylinder(0).totals().1, s.cylinder(0).work_total());
        let work = (r[1] - r0[1]) - (r[2] - r0[2]) - (r[3] - r0[3]);
        judge_a("保存（回転の系の気体の全エネルギー ＋ 仕事）", (u - u0) + (w - w0), n as f64 * 3.0 * 20.0, u0.abs());
        println!("保存（回転）刻み {dt:.1e} s：運動エネルギーの変化 {:.9} J，∫(T_g − T_f − T_L)ω dt {work:.9} J", ke - ke0);
        ((ke - ke0) - work).abs() / ke0
    });
    judge_b("保存（回転の運動エネルギー）", e, 3.0, 1e-12);
}

/// 長い試験（K-98）：4 気筒の燃焼あり（全開，3000 rpm）を動力計が保つ．周期定常の 1 サイクルの平均の回転数が目標に 1e-3 の幅で入る．
#[test]
fn long_k98_firing_speed_control() {
    let mut e = Inline4::new(cylinder(Some(Combustion::default()), 0.009), premixed(1.0), Some(RealGas::default()));
    e.reactions = true;
    e.dynamics = Some(Dynamics::new(stiff_speed(3000.0)));
    let mut s = e.build().unwrap();
    let w = 3000.0 * PI / 30.0;
    for _ in 0..10 {
        s.step(CYCLE / w).unwrap();
    }
    let r: Vec<_> = s.cylinder(0).cycle_series().map(|x| (x.rpm_mean, x.w_dyno)).collect();
    println!("K-98 燃焼：サイクルの平均の回転数と動力計の仕事 {:?}", r.iter().map(|x| format!("{:.3} rpm {:.1} J", x.0, x.1)).collect::<Vec<_>>());
    let last = r.last().unwrap().0;
    assert!((last - 3000.0).abs() <= 1e-3 * 3000.0, "K-98 燃焼：平均の回転数 {last} が目標に入らない");
}

/// 測ること（S-14 の 1〜3）：4 気筒の燃焼あり（全開，3000 rpm）を動力計で保ったときのサイクルの中の回転数の振れ，摩擦平均有効圧，軸トルク．
/// 動力計のトルクを 0 にして放したときの回転数の上がり方．回転数が自由な運転と一定の運転の 1 サイクルの時間（予測として記録．判定しない）．
#[test]
#[ignore]
fn measure_rotation() {
    let w = 3000.0 * PI / 30.0;
    let firing = |dyn_: Option<Dynamics>| {
        let mut e = Inline4::new(cylinder(Some(Combustion::default()), 0.009), premixed(1.0), Some(RealGas::default()));
        e.reactions = true;
        e.dynamics = dyn_;
        e.build().unwrap()
    };
    std::thread::scope(|sc| {
        let a = sc.spawn(|| {
            let mut s = firing(Some(Dynamics::new(stiff_speed(3000.0))));
            for _ in 0..10 {
                s.step(CYCLE / w).unwrap();
            }
            // 保った運転の 1 サイクル：回転数の振れ
            let (mut wmin, mut wmax) = (f64::INFINITY, 0.0_f64);
            let t0 = std::time::Instant::now();
            let t_end = s.time() + CYCLE / w;
            while s.time() < t_end - 1e-12 {
                s.step_once(t_end - s.time()).unwrap();
                wmin = wmin.min(s.omega());
                wmax = wmax.max(s.omega());
            }
            let sec = t0.elapsed().as_secs_f64();
            let r = s.cylinder(0).last_cycle().unwrap();
            let vd4 = 4.0 * s.cylinder(0).cfg.geom.vd();
            let imep: f64 = (0..4).map(|n| s.cylinder(n).last_cycle().unwrap().imep).sum::<f64>() / 4.0;
            let fmep = r.w_friction / vd4;
            let torque = r.w_dyno / CYCLE;
            let mut out = format!("保った運転（10 サイクルの後）：回転数 {:.1}〜{:.1} rpm（平均 {:.2}），IMEP {:.4} MPa，摩擦平均有効圧 {:.1} kPa，軸トルク（動力計） {:.2} N·m，1 サイクル {sec:.1} s\n", wmin * 30.0 / PI, wmax * 30.0 / PI, r.rpm_mean, imep / 1e6, fmep / 1e3, torque);
            // 放す：動力計のトルク 0
            let mut s2 = s;
            s2.set_dyno(Dyno::Torque(0.0));
            for k in 0..6 {
                s2.step(CYCLE / w).unwrap();
                out += &format!("  放して {} サイクル：平均の回転数 {:.1} rpm\n", k + 1, s2.cylinder(0).last_cycle().unwrap().rpm_mean);
            }
            out
        });
        let mut s = firing(None);
        s.step(CYCLE / w).unwrap();
        let t0 = std::time::Instant::now();
        s.step(CYCLE / w).unwrap();
        println!("回転数が一定の運転の 1 サイクル {:.1} s", t0.elapsed().as_secs_f64());
        println!("{}", a.join().unwrap());
    });
}

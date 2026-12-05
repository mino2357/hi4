//! 標準の 4 気筒の設定の見直しの材料を測る（記録．判定しない．どれも `#[ignore]`．手で走らせる）．
//! 記録は `docs/changes/2026-12-05-preset-review.md`．

use hi4_core::thermo::RealGas;
use hi4_core::{CamPhase, Combustion, CylinderConfig, CylinderWall, Dynamics, Dyno, Friction, Geometry, Heat, IgnitionControl, Inline4, Injection, Intercooler, System, TurboSetup, Valve, Y_AIR};
use std::f64::consts::PI;

fn log_line(name: &str, line: &str) {
    use std::io::Write;
    println!("{line}");
    if let Ok(dir) = std::env::var("HI4_OUT") {
        if let Ok(mut f) = std::fs::OpenOptions::new().create(true).append(true).open(format!("{dir}/{name}")) {
            let _ = writeln!(f, "{line}");
        }
    }
}

/// 変えるところ：回転数，過給，吸気の開口の比，燃焼の定数（$C_b$，$C_d$），排気の管（枝管，集合管，尾管）の壁の熱（倍率と壁温）と摩擦．
#[derive(Clone, Copy)]
struct Case {
    name: &'static str,
    rpm: f64,
    turbo: bool,
    psi: f64,
    cb: f64,
    cd: f64,
    ex_wall: Option<f64>,
    /// インタークーラ（既定の寸法）を入れる（過給だけ）
    ic: bool,
    /// 寸法を G-05（内径 84 mm，行程 90 mm，連接棒 145 mm）にする（偽なら 86 mm，86 mm，143.5 mm）
    g05: bool,
    /// 簡易計算の排気の温度 [K]（過給だけ）
    t03: f64,
    cycles: usize,
    /// ウェイストゲートの制御のゲイン $k_{wg}$（S-22 の既定は 0.5）
    kwg: f64,
    /// 標準の設定（S-31．`Inline4::standard_na`／`standard_turbo`）を使う．回転数，開口の比，触媒の有無だけをここで変える
    std: bool,
    cat: bool,
}

const BASE: Case = Case { name: "", rpm: 3000.0, turbo: false, psi: 1.0, cb: 13.0, cd: 3.5, ex_wall: None, ic: false, g05: false, t03: 1100.0, cycles: 16, kwg: 0.5, std: false, cat: true };

fn geom(u: Case) -> Geometry {
    if u.g05 {
        Geometry { bore: 0.084, stroke: 0.090, rod: 0.145, cr: 10.0 }
    } else {
        Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }
    }
}

fn build(u: Case) -> System {
    if u.std {
        let mut e = if u.turbo { Inline4::standard_turbo() } else { Inline4::standard_na() };
        e.rpm = u.rpm;
        e.intake_psi = u.psi;
        e.losses = true;
        e.loss_split = true;
        if !u.cat {
            e.catalyst = None;
        }
        return e.build().unwrap();
    }
    let valve = |o: f64, d: f64| Valve { theta_o: o.to_radians(), duration: 240f64.to_radians(), lmax: 0.009, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) };
    let comb = Combustion { c_b: u.cb, c_d: u.cd, control: Some(IgnitionControl::default()), ..Default::default() };
    let c = CylinderConfig { name: "気筒".into(), geom: geom(u), offset: 0.0, intake: valve(350.0, 0.033), exhaust: valve(140.0, 0.028), combustion: Some(comb), wall: Some(CylinderWall::default()), injection: Some(Injection { phi_target: Some(1.0), ..Default::default() }) };
    let mut e = Inline4::new(c, Y_AIR, Some(RealGas::default()));
    e.rpm = u.rpm;
    e.reactions = true;
    e.dynamics = Some(Dynamics::new(Dyno::Fixed));
    e.intake_psi = u.psi;
    e.losses = true;
    e.loss_split = true;
    if u.turbo {
        e.turbo = Some(TurboSetup { intercooler: u.ic.then(Intercooler::default), t03: u.t03, k_wg: u.kwg, ..Default::default() });
    }
    let mut parts = e.parts().unwrap();
    if let Some(tw) = u.ex_wall {
        // 管の順：吸気管，枝管 4，排気の枝管 4（5〜8），集合管（9），過給では尾管（10）
        let last = if u.turbo { 10 } else { 9 };
        for (c, _) in &mut parts.pipes[5..=last] {
            c.heat = Some(Heat { kh: 1.0, tw });
            c.friction = Some(Friction { kf: 1.0, f_re: 16.0 });
        }
    }
    System::build(parts).unwrap()
}

/// `cycles` サイクル回し，最後のサイクルの量を 1 行に記録する．
fn run(u: Case) {
    let mut s = build(u);
    let t0 = std::time::Instant::now();
    let period = 4.0 * PI / (u.rpm * PI / 30.0);
    for _ in 0..u.cycles - 1 {
        s.step(period).unwrap();
    }
    // 最後のサイクル：クランク角 1° ごとに，集合管のまん中の温度と質量流束，サージタンクの圧力を読む
    let (i_ex, n_s) = (s.pipe(9).n() / 2, 720);
    let (mut t_sum, mut mt, mut mf, mut p_sum, mut t3_sum) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for _ in 0..n_s {
        s.step(period / n_s as f64).unwrap();
        let (t, w) = (s.pipe(9).temperature(i_ex), s.pipe(9).prim(i_ex));
        t_sum += t;
        mt += w.rho * w.u * t;
        mf += w.rho * w.u;
        p_sum += s.volume_state(0).p;
        if u.turbo {
            t3_sum += s.volume_state(3).t;
        }
    }
    if s.loss_series().count() < u.cycles {
        s.step_once(f64::INFINITY).unwrap();
    }
    assert_eq!(s.loss_series().count(), u.cycles);
    let r = *s.loss_series().last().unwrap();
    let sp = s.loss_split().unwrap();
    let recs: Vec<_> = (0..4).map(|i| *s.cylinder(i).cycle_series().last().unwrap()).collect();
    let mean = |f: &dyn Fn(&hi4_core::CycleRecord) -> f64| recs.iter().map(f).sum::<f64>() / 4.0;
    let b = s.cylinder(0).burn_state();
    let pc = |x: f64| 100.0 * x / r.e_fuel;
    let g = geom(u);
    let vd = 4.0 * PI / 4.0 * g.bore * g.bore * g.stroke;
    // 過給圧の制御の記録の4 サイクルおき（過給圧 [kPa]，ウェイストゲートの面積の最大に対する比，過給機の回転 [1000 rpm]）
    let bs: Vec<_> = s.boost_series().copied().collect();
    let a_max = s.boost_control().map(|c| c.a_max).unwrap_or(1.0);
    let boost = if bs.is_empty() { String::new() } else { format!("；過給圧の制御（4 サイクルおき）{}", bs.iter().rev().step_by(4).rev().map(|b| format!("{:.1} kPa・{:.2}・{:.0}", b.p_boost / 1e3, b.a_wg / a_max, b.omega * 30.0 / PI / 1e3)).collect::<Vec<_>>().join("，")) };
    log_line(
        "preset.txt",
        &format!(
            "{}（{:.0} rpm，過給 {}，開口の比 {}，C_b {}，C_d {}，排気の壁 {:?}，G-05 {}，{} サイクル．{:.0} s）：点火 {:.2}°，θ_50 {:.2}°，I_K,e の最大 {:.3}，燃焼の期間 {:.1}°，S_L {:.3} m/s，残留ガスの割合 {:.3}，p_max {:.2} MPa；E_f {:.0} J，BMEP {:.3} MPa，軸 {:.2} %，筒内の壁 {:.2} %，管の壁 {:.2} %，排気の顕熱 {:.2} %，ポンプ仕事 {:.2} %，η_comb η_ig {:.2} %，時間損失 {:.2} %，冷却損失 {:.2} %，ε_res {:+.2} %；集合管の温度 時間の平均 {:.0} K，質量流束の重み {:.0} K{}；サージタンクの圧力 {:.1} kPa{}",
            u.name,
            u.rpm,
            u.turbo,
            u.psi,
            u.cb,
            u.cd,
            u.ex_wall,
            u.g05,
            u.cycles,
            t0.elapsed().as_secs_f64(),
            mean(&|x| x.theta_ign).to_degrees(),
            mean(&|x| x.theta_50.unwrap_or(f64::NAN)).to_degrees(),
            recs.iter().map(|x| x.ik_e).fold(0.0, f64::max),
            b.dtb.to_degrees(),
            b.s_l,
            mean(&|x| x.xb_ivc),
            mean(&|x| x.p_max) / 1e6,
            r.e_fuel,
            r.w_brake / vd / 1e6,
            pc(r.w_brake),
            pc(r.q_cyl),
            pc(r.q_pipe),
            pc(r.dh_sens),
            pc(r.w_pump),
            100.0 * r.eta_comb.unwrap_or(f64::NAN) * r.eta_ig.unwrap_or(f64::NAN),
            100.0 * sp.d_time.unwrap_or(f64::NAN),
            100.0 * sp.d_cool.unwrap_or(f64::NAN),
            pc(r.eps_res),
            t_sum / n_s as f64,
            mt / mf,
            if u.turbo { format!("，タービンの入口の容積 {:.0} K", t3_sum / n_s as f64) } else { String::new() },
            p_sum / n_s as f64 / 1e3,
            boost,
        ),
    );
}

fn run_all(cases: &[Case]) {
    let next = std::sync::atomic::AtomicUsize::new(0);
    std::thread::scope(|sc| {
        for _ in 0..2 {
            sc.spawn(|| loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                let Some(&c) = cases.get(i) else { break };
                run(c);
            });
        }
    });
}

/// 今の設定の値（排気の温度，サージタンクの圧力を足して読む）と，排気の管の壁の熱と摩擦だけを入れたとき．
#[test]
#[ignore]
fn measure_preset_base() {
    run_all(&[
        Case { name: "今の設定 NA", ..BASE },
        Case { name: "今の設定 過給", turbo: true, ..BASE },
        Case { name: "排気の壁 900 K NA", ex_wall: Some(900.0), ..BASE },
        Case { name: "排気の壁 900 K 過給", turbo: true, ex_wall: Some(900.0), ..BASE },
    ]);
}

/// 燃焼の定数を小さくしたとき（$C_b$ = 9.5，$C_d$ = 1.4）．
#[test]
#[ignore]
fn measure_preset_burn() {
    let f = Case { cb: 9.5, cd: 1.4, ..BASE };
    run_all(&[
        Case { name: "速い燃焼 NA", ..f },
        Case { name: "速い燃焼 NA", rpm: 2000.0, ..f },
        Case { name: "速い燃焼 過給", turbo: true, ..f },
        Case { name: "速い燃焼 過給", rpm: 2000.0, turbo: true, ..f },
        Case { name: "速い燃焼＋排気の壁 900 K NA", ex_wall: Some(900.0), ..f },
        Case { name: "速い燃焼＋排気の壁 900 K 過給", turbo: true, ex_wall: Some(900.0), ..f },
    ]);
}

/// 吸気の開口の比を小さくしたとき（NA 2000 rpm．今の燃焼の定数）．
#[test]
#[ignore]
fn measure_preset_throttle() {
    let f = Case { rpm: 2000.0, ..BASE };
    run_all(&[Case { name: "開口の比", psi: 0.1, ..f }, Case { name: "開口の比", psi: 0.05, ..f }, Case { name: "開口の比", psi: 0.02, ..f }, Case { name: "開口の比", psi: 0.01, ..f }]);
}

/// 過給にインタークーラを入れたとき（速い燃焼＋排気の壁 900 K）．
#[test]
#[ignore]
fn measure_preset_turbo() {
    let f = Case { turbo: true, cb: 9.5, cd: 1.4, ex_wall: Some(900.0), ic: true, ..BASE };
    run_all(&[Case { name: "速い燃焼＋排気の壁 900 K＋インタークーラ 過給", ..f }, Case { name: "速い燃焼＋排気の壁 900 K＋インタークーラ 過給", rpm: 2000.0, ..f }]);
}

/// 案の標準の設定（G-05 の寸法，速い燃焼，排気の壁 900 K．過給はインタークーラと，簡易計算の排気の温度 1250 K）：全負荷，部分負荷，過給の周期定常まで．
#[test]
#[ignore]
fn measure_preset_candidate() {
    let na = Case { cb: 9.5, cd: 1.4, ex_wall: Some(900.0), g05: true, ..BASE };
    let tc = Case { turbo: true, ic: true, t03: 1250.0, cycles: 48, ..na };
    run_all(&[
        Case { name: "案 過給", ..tc },
        Case { name: "案 過給", rpm: 2000.0, ..tc },
        Case { name: "案 NA", ..na },
        Case { name: "案 NA", rpm: 2000.0, ..na },
        Case { name: "案 NA", rpm: 2000.0, psi: 0.05, ..na },
        Case { name: "案 NA", rpm: 2000.0, psi: 0.02, ..na },
    ]);
}

/// サイクルごとの系列を CSV に書く（制御の動きを見る）：過給圧の制御の記録，容積の圧力と温度，点火，触媒を置く位置の気体の温度．
fn run_series(u: Case, file: &str) {
    let mut s = build(u);
    let period = 4.0 * PI / (u.rpm * PI / 30.0);
    let g = if u.std { Geometry { bore: 0.084, stroke: 0.090, rod: 0.145, cr: 10.0 } } else { geom(u) };
    let vd = 4.0 * PI / 4.0 * g.bore * g.bore * g.stroke;
    // 触媒を置く位置（S-31 の案）：NA は集合管（管 9）の合流部から 0.5 m，過給は尾管（管 10）のタービンの出口から 0.3 m
    let (pc, xc) = if u.turbo { (10, 0.3) } else { (9, 0.5) };
    let cell = |p: usize, x: f64| (0..s.pipe(p).n()).min_by(|&a, &b| (s.pipe(p).x(a) - x).abs().total_cmp(&(s.pipe(p).x(b) - x).abs())).unwrap();
    let (i_cat, i_col) = (cell(pc, xc), s.pipe(9).n() / 2);
    log_line(file, "cycle,p_surge_kPa,p_comp_out_kPa,a_wg_ratio,n_tc_krpm,ign_deg,theta50_deg,ik_max,bmep_MPa,t_turbine_in_K,t_collector_K,t_precat_mean_K,t_precat_flow_K,t_precat_max_K,e_fuel_J,brake_pct,q_cyl_pct,q_pipe_pct,dh_sens_pct,eps_res_pct");
    let n_s = 720;
    for k in 1..=u.cycles {
        let (mut p0, mut p2, mut t3, mut tc, mut tm, mut mt, mut mf, mut tmax) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0f64);
        for _ in 0..n_s {
            s.step(period / n_s as f64).unwrap();
            p0 += s.volume_state(0).p;
            if u.turbo {
                p2 += s.volume_state(2).p;
                t3 += s.volume_state(3).t;
            }
            tc += s.pipe(9).temperature(i_col);
            let (t, w) = (s.pipe(pc).temperature(i_cat), s.pipe(pc).prim(i_cat));
            tm += t;
            mt += w.rho * w.u * t;
            mf += w.rho * w.u;
            tmax = tmax.max(t);
        }
        if s.loss_series().count() < k {
            s.step_once(f64::INFINITY).unwrap();
        }
        let r = *s.loss_series().last().unwrap();
        let recs: Vec<_> = (0..4).map(|i| *s.cylinder(i).cycle_series().last().unwrap()).collect();
        let mean = |f: &dyn Fn(&hi4_core::CycleRecord) -> f64| recs.iter().map(f).sum::<f64>() / 4.0;
        let b = s.boost_series().last().copied();
        let a_max = s.boost_control().map(|c| c.a_max).unwrap_or(1.0);
        let n = n_s as f64;
        log_line(
            file,
            &format!(
                "{k},{:.2},{:.2},{:.4},{:.2},{:.2},{:.2},{:.3},{:.4},{:.1},{:.1},{:.1},{:.1},{:.1},{:.1},{:.2},{:.2},{:.2},{:.2},{:.2}",
                p0 / n / 1e3,
                if u.turbo { p2 / n / 1e3 } else { f64::NAN },
                b.map_or(f64::NAN, |b| b.a_wg / a_max),
                b.map_or(f64::NAN, |b| b.omega * 30.0 / PI / 1e3),
                mean(&|x| x.theta_ign).to_degrees(),
                mean(&|x| x.theta_50.unwrap_or(f64::NAN)).to_degrees(),
                recs.iter().map(|x| x.ik_e).fold(0.0, f64::max),
                r.w_brake / vd / 1e6,
                if u.turbo { t3 / n } else { f64::NAN },
                tc / n,
                tm / n,
                mt / mf,
                tmax,
                r.e_fuel,
                100.0 * r.w_brake / r.e_fuel,
                100.0 * r.q_cyl / r.e_fuel,
                100.0 * r.q_pipe / r.e_fuel,
                100.0 * r.dh_sens / r.e_fuel,
                100.0 * r.eps_res / r.e_fuel
            ),
        );
    }
}

/// 制御の動きを見る系列（案の標準の設定）：過給の全負荷（3000，2000 rpm．80 サイクル），過給の部分負荷（開口の比 0.05），NA の全負荷．
#[test]
#[ignore]
fn measure_preset_series() {
    let na = Case { cb: 9.5, cd: 1.4, ex_wall: Some(900.0), g05: true, ..BASE };
    let tc = Case { turbo: true, ic: true, t03: 1250.0, cycles: 80, ..na };
    // 標準の設定（S-31）で測り直す
    let _ = (na, tc);
    let sn = Case { std: true, cycles: 40, ..BASE };
    let st = Case { std: true, turbo: true, cycles: 110, ..BASE };
    let all = [
        (st, "std_tc3000.csv"),
        (Case { rpm: 2000.0, ..st }, "std_tc2000.csv"),
        (sn, "std_na3000.csv"),
        (Case { rpm: 2000.0, ..sn }, "std_na2000.csv"),
        (Case { rpm: 2000.0, psi: 0.05, ..sn }, "std_na2000_psi005.csv"),
        (Case { rpm: 2000.0, psi: 0.02, ..sn }, "std_na2000_psi002.csv"),
    ];
    // HI4_CASES（番号をコンマで）で走らせるものを選び，HI4_THREADS で同時に走らせる数を決める（既定は全部，2）
    let pick: Option<Vec<usize>> = std::env::var("HI4_CASES").ok().map(|v| v.split(',').filter_map(|x| x.trim().parse().ok()).collect());
    let cases: Vec<_> = all.iter().enumerate().filter(|(i, _)| pick.as_ref().is_none_or(|p| p.contains(i))).map(|(_, c)| *c).collect();
    let threads: usize = std::env::var("HI4_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(2);
    let next = std::sync::atomic::AtomicUsize::new(0);
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                let Some(&(c, f)) = cases.get(i) else { break };
                run_series(c, f);
            });
        }
    });
}

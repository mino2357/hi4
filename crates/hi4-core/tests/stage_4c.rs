//! 段階 4c の物理テスト（S-15：運転点の計算，空燃比と点火時期の制御，性能の指標，掃引）．関数の名前は確かめることの番号（K-nn）で始める（長い試験は long_）．

mod common;
use common::*;
use hi4_core::thermo::{RealGas, Warm};
use hi4_core::{run_point, CamPhase, Combustion, CylinderConfig, CylinderInit, CylinderWall, Dynamics, Dyno, EndConfig, Engine, Geometry, IgnitionControl, Inline4, Injection, Link, OpOptions, OpPoint, PipeConfig, Prim, Sweep, System, SystemError, SystemParts, Valve, NY, Y_AIR};
use std::f64::consts::PI;

const CYCLE: f64 = 4.0 * PI;

fn geom() -> Geometry {
    Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }
}

fn valve(open_deg: f64, lmax: f64, d: f64) -> Valve {
    Valve { theta_o: open_deg.to_radians(), duration: 240f64.to_radians(), lmax, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) }
}

fn cylinder(comb: Option<Combustion>, inj: Option<Injection>) -> CylinderConfig {
    CylinderConfig { name: "気筒".into(), geom: geom(), offset: 0.0, intake: valve(350.0, 0.009, 0.033), exhaust: valve(140.0, 0.009, 0.028), combustion: comb, wall: comb.map(|_| CylinderWall::default()), injection: inj }
}

fn rho_pt(g: &RealGas, p: f64, t: f64, y: &[f64; NY]) -> f64 {
    let mut w = Warm::default();
    let mut rho = p / (g.r_air() * t);
    for _ in 0..60 {
        rho = p / (g.props(t, rho, y, &mut w).unwrap().r * t);
    }
    rho
}

/// 1 気筒と吸排気の管（各 0.3 m，`n` セル）．吸気の入口の開口の比は `psi`．`real` なら 6 成分（反応あり），でなければ比熱が一定の空気．
fn single(point: &OpPoint, comb: Option<Combustion>, inj: Option<Injection>, real: bool, n: usize, dynamics: Dynamics) -> Result<System, SystemError> {
    let g = RealGas::default();
    let mk = || {
        let mut c = PipeConfig::uniform(air(), n, 0.3, 0.04);
        if real {
            c.real = Some(g.clone());
            c.reactions = true;
        }
        c
    };
    let rho = if real { rho_pt(&g, 101_325.0, 300.0, &Y_AIR) } else { 101_325.0 / (287.0 * 300.0) };
    let init = vec![Prim { rho, u: 0.0, p: 101_325.0, y: Y_AIR }; n];
    let inlet = Link::Fixed(EndConfig { psi: point.load, p0: 101_325.0, t0: 300.0, y0: Y_AIR });
    let outlet = Link::Fixed(EndConfig { psi: 1.0, p0: 101_325.0, t0: 300.0, y0: Y_AIR });
    let mut en = Engine::new(point.rpm);
    en.theta0 = PI;
    en.dynamics = Some(dynamics);
    System::build(SystemParts {
        pipes: vec![(mk(), init.clone()), (mk(), init)],
        cylinders: vec![(cylinder(comb, inj), CylinderInit { p: 101_325.0, t: 300.0, y: Y_AIR, burned: None })],
        links: vec![[inlet, Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, outlet]],
        engine: Some(en),
        real: real.then(|| g.clone()),
        reactions: real,
        ..Default::default()
    })
}

/// K-100（判定 A）：噴射を吸気弁の閉じの後（600°）にし，気化の時定数を小さく（0.1 ms．点火までの 3.3 ms で e^{-33}）して点火までに全部気化する条件で，最初の燃えるサイクル
/// （筒内の初めの気体は空気だけ）の点火の時点の当量比が，目標（1.0，1.2）と丸めで合う．
#[test]
fn k100_e_n03_e_n04_injection_amount() {
    std::thread::scope(|sc| {
        let hs: Vec<_> = [1.0, 1.2]
            .map(|phi| {
                sc.spawn(move || {
                    let inj = Injection { theta_inj: 600f64.to_radians(), tau_ev: 1e-4, phi_target: Some(phi), ..Default::default() };
                    let p = OpPoint { rpm: 3000.0, load: 1.0 };
                    let mut s = single(&p, Some(Combustion::default()), Some(inj), true, 14, Dynamics::new(Dyno::Fixed)).unwrap();
                    while s.cylinder(0).cycle_series().count() < 2 {
                        s.step(0.1 * CYCLE / (3000.0 * PI / 30.0)).unwrap();
                    }
                    let r = s.cylinder(0).cycle_series().nth(1).copied().unwrap();
                    println!("K-100 φ_t {phi}：点火の時点の当量比 {:.15}，噴いた質量 {:.6e} kg，η_b {:.4}", r.phi_c, r.m_inj, r.eta_b);
                    // 噴射と気化の質量はステップごとに足していくので，丸めの上界はステップの数に比例する
                    judge_a(&format!("K-100 φ_t {phi}"), r.phi_c - phi, s.steps() as f64 * 3.0, phi);
                })
            })
            .into_iter()
            .collect();
        for h in hs {
            h.join().unwrap();
        }
    });
}

/// K-102，K-103 の速い試験の系：1 気筒（燃焼なし，比熱が一定の気体，回転数一定），運転点の負荷は吸気の入口の開口の比．
fn motoring_point(p: &OpPoint) -> Result<System, SystemError> {
    single(p, None, None, false, 14, Dynamics::new(Dyno::Fixed))
}

fn key(r: &hi4_core::OpResult) -> String {
    format!("{:?} {:?} {:?} {:?} {:?} {:?}", r.point, r.imep, r.w_brake, r.torque, r.cycles, r.p_max)
}

/// K-102（判定 C eps_cyc．ここではビットまで同じ）：3 点の掃引の結果が，それぞれの点を単独で計算した結果と合う（どの点も同じ初めの状態から計算する）．
/// K-103：掃引を 2 点目で止めて再開した結果が，止めずに計算した結果と同じ．
#[test]
fn k102_k103_e_a02_sweep_independent_resume() {
    let opt = OpOptions { max_cycles: 2, ..Default::default() };
    let pts = vec![OpPoint { rpm: 2000.0, load: 1.0 }, OpPoint { rpm: 3000.0, load: 0.3 }, OpPoint { rpm: 4000.0, load: 0.1 }];
    let (full, alone, resumed) = std::thread::scope(|sc| {
        let a = sc.spawn(|| {
            let mut sw = Sweep::new(pts.clone());
            sw.run_all(&motoring_point, &opt).unwrap();
            sw.results
        });
        let b = sc.spawn(|| pts.iter().rev().map(|p| run_point(&motoring_point, *p, &opt).unwrap()).collect::<Vec<_>>());
        let c = sc.spawn(|| {
            let mut sw = Sweep::new(pts.clone());
            sw.run_next(&motoring_point, &opt).unwrap();
            sw.run_next(&motoring_point, &opt).unwrap();
            // 止めて，それまでの結果と点の列から作り直して続ける
            let mut sw2 = Sweep { points: pts.clone(), results: sw.results.clone() };
            sw2.run_all(&motoring_point, &opt).unwrap();
            sw2.results
        });
        (a.join().unwrap(), b.join().unwrap(), c.join().unwrap())
    });
    for (k, r) in full.iter().enumerate() {
        println!("K-102 点 {k}：{:?}，IMEP {:.1} Pa，軸トルク {:.4} N·m，BSFC {:?}，正味熱効率 {:?}", r.point, r.imep[0], r.torque, r.bsfc, r.eta_th);
        assert_eq!(key(r), key(&alone[pts.len() - 1 - k]), "K-102：点 {k} が単独の計算と違う");
        assert_eq!(key(r), key(&resumed[k]), "K-103：点 {k} が再開した計算と違う");
        assert!(r.bsfc.is_none() && r.eta_th.is_none(), "燃料が無いのに BSFC か正味熱効率がある");
        assert!(r.torque.is_finite() && r.power.is_finite() && r.bmep.is_finite());
    }
}

/// E-A17 の形：回転数を一定に保つ運転の 1 サイクルで W_b = ∮T_g dθ − W_f（慣性のトルクの 1 サイクルの積分は 0 なので，その刻みの誤差の大きさで）．
/// 回転数が自由で動力計が回転数を保つ運転で，W_b が ∮T_L dθ と丸めで合う．
#[test]
fn k102_e_a17_brake_work() {
    let p = OpPoint { rpm: 3000.0, load: 1.0 };
    let w = 3000.0 * PI / 30.0;
    let mut s = motoring_point(&p).unwrap();
    for _ in 0..3 {
        s.step(CYCLE / w).unwrap();
    }
    let r = s.cylinder(0).last_cycle().unwrap();
    println!("E-A17 回転数一定：W_b {:.6} J，∮T_g dθ − W_f {:.6} J", r.w_brake, r.w_gas_torque - r.w_friction);
    assert!((r.w_brake - (r.w_gas_torque - r.w_friction)).abs() <= 1e-3 * r.w_gas_torque.abs().max(r.w_friction.abs()), "E-A17：回転数一定で W_b が ∮T_g dθ − W_f と合わない");
    let (i, wn) = (0.17, 30.0);
    let mut s2 = single(&p, None, None, false, 14, Dynamics::new(Dyno::Speed { rpm: 3000.0, kp: 2.0 * i * wn, ki: i * wn * wn })).unwrap();
    for _ in 0..3 {
        s2.step(CYCLE / w).unwrap();
    }
    let r2 = s2.cylinder(0).last_cycle().unwrap();
    println!("E-A17 回転数自由：W_b {:.9} J，∮T_L dθ {:.9} J", r2.w_brake, r2.w_dyno);
    judge_a("E-A17 回転数自由で W_b と ∮T_L dθ", r2.w_brake - r2.w_dyno, s2.steps() as f64 * 3.0 * 4.0, r2.w_dyno.abs().max(1.0) * 10.0);
}

/// 4 気筒（直噴，燃焼あり，ノックの制御あり，回転数一定）の系．
fn inline4_point(p: &OpPoint) -> Result<System, SystemError> {
    let comb = Combustion { control: Some(IgnitionControl::default()), ..Default::default() };
    let inj = Injection { phi_target: Some(1.0), ..Default::default() };
    let mut e = Inline4::new(cylinder(Some(comb), Some(inj)), Y_AIR, Some(RealGas::default()));
    e.reactions = true;
    e.rpm = p.rpm;
    e.intake_psi = p.load;
    e.dynamics = Some(Dynamics::new(Dyno::Fixed));
    e.build()
}

/// 長い試験：4 気筒の燃焼ありの全負荷の運転点が周期定常に収束し，指標が有限で，BMEP = IMEP の平均 − 摩擦平均有効圧（回転数一定）．
#[test]
fn long_k102_inline4_full_load_point() {
    let r = run_point(&inline4_point, OpPoint { rpm: 3000.0, load: 1.0 }, &OpOptions::default()).unwrap();
    let imep = r.imep.iter().sum::<f64>() / 4.0;
    println!("全負荷 3000 rpm：収束 {}（{} サイクル），BMEP {:.4} MPa，IMEP の平均 {:.4} MPa，軸トルク {:.2} N·m，BSFC {:?} g/kWh，正味熱効率 {:?}，点火 {:?}", r.converged, r.cycles, r.bmep / 1e6, imep / 1e6, r.torque, r.bsfc.map(|b| b * 3.6e9), r.eta_th, r.theta_ign.iter().map(|x| format!("{:.1}", x.to_degrees())).collect::<Vec<_>>());
    assert!(r.converged, "全負荷の運転点が収束しない");
    assert!(r.bsfc.is_some_and(|b| b > 0.0) && r.eta_th.is_some_and(|e| e > 0.0 && e < 1.0));
    println!("BMEP {:.6} MPa，IMEP の平均 − FMEP {:.6} MPa", r.bmep / 1e6, (imep - r.fmep) / 1e6);
    assert!((r.bmep - (imep - r.fmep)).abs() <= 1e-3 * r.bmep.abs(), "BMEP が IMEP の平均 − FMEP と合わない");
}

/// 測ること（S-15 の 1〜3）：全負荷の性能曲線と，3000 rpm の負荷の掃引（予測として記録．判定しない）．
#[test]
#[ignore]
fn measure_performance() {
    let curve: Vec<OpPoint> = [1500.0, 2000.0, 3000.0, 4000.0, 5000.0, 6000.0].iter().map(|&rpm| OpPoint { rpm, load: 1.0 }).chain([0.3, 0.1, 0.05].iter().map(|&load| OpPoint { rpm: 3000.0, load })).collect();
    std::thread::scope(|sc| {
        let hs: Vec<_> = curve
            .iter()
            .map(|&p| {
                sc.spawn(move || {
                    let t0 = std::time::Instant::now();
                    let r = run_point(&inline4_point, p, &OpOptions::default()).unwrap();
                    let fmt = |v: &Vec<f64>, f: f64| v.iter().map(|x| format!("{:.3}", x * f)).collect::<Vec<_>>().join(" ");
                    format!(
                        "{:.0} rpm，ψ {}：収束 {}（{} サイクル，{:.0} s），軸トルク {:.1} N·m，BMEP {:.3} MPa，軸出力 {:.1} kW，BSFC {:?} g/kWh，正味熱効率 {:?}，体積効率 [{}]，IMEP [{}] MPa，点火 [{}]°",
                        p.rpm,
                        p.load,
                        r.converged,
                        r.cycles,
                        t0.elapsed().as_secs_f64(),
                        r.torque,
                        r.bmep / 1e6,
                        r.power / 1e3,
                        r.bsfc.map(|b| (b * 3.6e9 * 10.0).round() / 10.0),
                        r.eta_th.map(|e| (e * 1e4).round() / 1e4),
                        fmt(&r.eta_v_atm, 1.0),
                        fmt(&r.imep, 1e-6),
                        fmt(&r.theta_ign, 180.0 / PI)
                    )
                })
            })
            .collect();
        for h in hs {
            println!("{}", h.join().unwrap());
        }
    });
}

/// 測ること：2000 rpm の全負荷で，気筒ごとの点火時期とノックの指標のサイクルごとの履歴（初めのクランク角を変えて，遅れる気筒が入れ替わるかを見る）．
#[test]
#[ignore]
fn measure_knock_history_by_cylinder() {
    std::thread::scope(|sc| {
        let hs: Vec<_> = [PI, 2.0 * PI]
            .map(|th0| {
                sc.spawn(move || {
                    let comb = Combustion { control: Some(IgnitionControl::default()), ..Default::default() };
                    let inj = Injection { phi_target: Some(1.0), ..Default::default() };
                    let mut e = Inline4::new(cylinder(Some(comb), Some(inj)), Y_AIR, Some(RealGas::default()));
                    e.reactions = true;
                    e.rpm = 2000.0;
                    e.theta0 = th0;
                    e.dynamics = Some(Dynamics::new(Dyno::Fixed));
                    let mut s = e.build().unwrap();
                    let w = 2000.0 * PI / 30.0;
                    for _ in 0..12 {
                        s.step(CYCLE / w).unwrap();
                    }
                    let mut out = format!("初めのクランク角 {:.0}°\n", th0.to_degrees());
                    for n in 0..4 {
                        out += &format!("  気筒 {}：", n + 1);
                        for r in s.cylinder(n).cycle_series() {
                            out += &format!("[{:.2}° I {:.3}{}] ", r.theta_ign.to_degrees(), r.ik_e, if r.knock { " K" } else { "" });
                        }
                        let b = s.cylinder(n).burn_state();
                        out += &format!("\n    制御の状態：θ_K {:?}，θ_S {:?}，MBT {:?}\n", b.ign.k.map(|x| (x.0.to_degrees() * 100.0).round() / 100.0), b.ign.s.map(|x| (x.0.to_degrees() * 100.0).round() / 100.0), b.ign.mbt.map(|x| (x.to_degrees() * 100.0).round() / 100.0));
                    }
                    out
                })
            })
            .into_iter()
            .collect();
        for h in hs {
            println!("{}", h.join().unwrap());
        }
    });
}

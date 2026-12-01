//! 段階 4d の物理テスト（S-16：高負荷の燃料の増量と，排気の温度の制限）．関数の名前は確かめることの番号（K-nn）で始める（長い試験は long_）．

mod common;
use common::*;
use hi4_core::thermo::{RealGas, Warm};
use hi4_core::{exhaust_mean, phi_target_update, run_point, CamPhase, Combustion, CylinderConfig, CylinderInit, CylinderWall, Dynamics, Dyno, EndConfig, Engine, ExhaustLimit, Geometry, IgnitionControl, Inline4, Injection, Link, OpOptions, OpPoint, PipeConfig, Prim, System, SystemError, SystemParts, Valve, NY, Y_AIR};
use std::f64::consts::PI;

const CYCLE: f64 = 4.0 * PI;
const DT_EX: f64 = 5.0;

fn geom() -> Geometry {
    Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }
}

fn valve(open_deg: f64, lmax: f64, d: f64) -> Valve {
    Valve { theta_o: open_deg.to_radians(), duration: 240f64.to_radians(), lmax, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) }
}

fn cylinder(comb: Combustion, phi: f64) -> CylinderConfig {
    let inj = Injection { phi_target: Some(phi), ..Default::default() };
    CylinderConfig { name: "気筒".into(), geom: geom(), offset: 0.0, intake: valve(350.0, 0.009, 0.033), exhaust: valve(140.0, 0.009, 0.028), combustion: Some(comb), wall: Some(CylinderWall::default()), injection: Some(inj) }
}

fn rho_pt(g: &RealGas, p: f64, t: f64, y: &[f64; NY]) -> f64 {
    let mut w = Warm::default();
    let mut rho = p / (g.r_air() * t);
    for _ in 0..60 {
        rho = p / (g.props(t, rho, y, &mut w).unwrap().r * t);
    }
    rho
}

/// 1 気筒（直噴，燃焼あり，6 成分，回転数一定）と吸排気の管（各 0.3 m，14 セル）．排気の温度は排気の管（管 1）の気筒の側の端で測る．
fn single(rpm: f64, limit: ExhaustLimit) -> Result<System, SystemError> {
    let g = RealGas::default();
    let n = 14;
    let mk = || {
        let mut c = PipeConfig::uniform(air(), n, 0.3, 0.04);
        c.real = Some(g.clone());
        c.reactions = true;
        c
    };
    let init = vec![Prim { rho: rho_pt(&g, 101_325.0, 300.0, &Y_AIR), u: 0.0, p: 101_325.0, y: Y_AIR }; n];
    let atm = Link::Fixed(EndConfig { psi: 1.0, p0: 101_325.0, t0: 300.0, y0: Y_AIR });
    let mut en = Engine::new(rpm);
    en.theta0 = PI;
    en.dynamics = Some(Dynamics::new(Dyno::Fixed));
    System::build(SystemParts {
        pipes: vec![(mk(), init.clone()), (mk(), init)],
        cylinders: vec![(cylinder(Combustion::default(), limit.phi_set), CylinderInit { p: 101_325.0, t: 300.0, y: Y_AIR, burned: None })],
        links: vec![[atm, Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, atm]],
        engine: Some(en),
        exhaust_limit: Some(ExhaustLimit { pipe: 1, left: true, ..limit }),
        ..Default::default()
    })
}

/// K-104（判定 A）：排気の温度の平均が上限より低ければ，目標の当量比は設定の値のまま（ビットまで）．平均が「無い」サイクルと NaN では前の値のまま．
/// 正味の流量が十分に正でないとき（0 以下，通った量の 1 割より小さい）は平均が「無い」（S-16 の手順 2）．
/// 機関（1 気筒，3 サイクル）：上限を 2000 K にした運転で φ_t が設定の値のまま．平均が，テストの側で積んだ値と ε_cyc で合う．
#[test]
fn k104_e_n01_e_n02_below_limit() {
    let c = ExhaustLimit::new(1.0);
    for t in [300.0, 900.0, 1222.999] {
        assert_eq!(phi_target_update(&c, 1.0, Some(t)), 1.0, "K-104：上限より低いのに当量比が動いた（{t} K）");
    }
    for phi in [1.0, 1.137, 1.3] {
        assert_eq!(phi_target_update(&c, phi, None), phi, "K-104：平均が無いのに当量比が動いた");
        assert_eq!(phi_target_update(&c, phi, Some(f64::NAN)), phi, "K-104：NaN で当量比が動いた");
        assert_eq!(phi_target_update(&c, phi, Some(f64::INFINITY)), phi, "K-104：∞ で当量比が動いた");
    }
    // 分母のガード
    assert_eq!(exhaust_mean(1000.0, 1.0, 1.0), Some(1000.0));
    assert_eq!(exhaust_mean(1000.0, 0.0, 1.0), None, "K-104：正味の流量が 0 で平均がある");
    assert_eq!(exhaust_mean(-1000.0, -1.0, 1.0), None, "K-104：正味の流量が負で平均がある");
    assert_eq!(exhaust_mean(50.0, 0.05, 1.0), None, "K-104：行きと戻りが打ち消し合っているのに平均がある");
    assert_eq!(exhaust_mean(f64::NAN, 1.0, 1.0), None);
    assert!(exhaust_mean(110.0, 0.11, 1.0).is_some());
    // 機関
    let mut s = single(3000.0, ExhaustLimit { t_lim: 2000.0, ..ExhaustLimit::new(1.0) }).unwrap();
    let w = 3000.0 * PI / 30.0;
    let mut mine = vec![];
    for _ in 0..3 {
        let (mut mt, mut m) = (0.0, 0.0);
        let t_end = s.time() + CYCLE / w;
        while s.time() < t_end - 1e-12 {
            let dt = s.step_once(t_end - s.time()).unwrap();
            // 最後の段（t + Δt/2 の状態）の面の流束は，ステップの中点の値（中点則）
            let p = s.pipe(1);
            let (f, area) = p.end_flux_value(true);
            mt += dt * f.m * area * p.temperature(0);
            m += dt * f.m * area;
        }
        mine.push(mt / m);
    }
    let rec: Vec<_> = s.exhaust_series().copied().collect();
    assert_eq!(rec.len(), 3, "K-104：サイクルの記録の数");
    for (k, r) in rec.iter().enumerate() {
        let t = r.t_ex.expect("排気の温度の平均");
        println!("K-104 機関 サイクル {k}：排気の温度の平均 {t:.3} K（テストの側 {:.3} K），φ_t {}", mine[k], r.phi_t);
        assert_eq!(r.phi_t, 1.0, "K-104：上限より低いのに当量比が動いた");
        assert!((t - mine[k]).abs() <= 1e-3 * t, "K-104：排気の温度の平均がテストの側の値と合わない");
    }
    assert_eq!(s.phi_target(), Some(1.0));
}

/// K-105（判定 C dT_ex．速い試験）：制御の式を，作った応答（排気の温度の平均 = T_1 − s (φ − 1) を 1 サイクル遅れで返す）に当てる．
/// 設定の当量比で上限を超える場合は，排気の温度の平均が上限に δT_ex の幅で入るか，当量比が上限の値に（ビットまで）一致して留まる．
#[test]
fn k105_e_n01_e_n02_limit_control() {
    let c = ExhaustLimit::new(1.0);
    for (t1, slope) in [(1300.0, 200.0), (1300.0, 400.0), (1300.0, 800.0), (1250.0, 200.0), (1600.0, 800.0)] {
        let plant = |phi: f64| t1 - slope * (phi - 1.0);
        let (mut phi, mut phi_prev) = (c.phi_set, c.phi_set);
        for _ in 0..200 {
            // このサイクルの排気は，1 つ前のサイクルの当量比で燃えた気体
            let next = phi_target_update(&c, phi, Some(plant(phi_prev)));
            (phi_prev, phi) = (phi, next);
            assert!(phi.is_finite() && phi >= c.phi_set && phi <= c.phi_max, "K-105：当量比 {phi} が範囲の外");
        }
        let t = plant(phi);
        println!("K-105 作った応答（T_1 {t1} K，傾き {slope} K）：φ_t {phi:.6}，排気の温度の平均 {t:.3} K（上限 {} K）", c.t_lim);
        assert!((t - c.t_lim).abs() <= DT_EX || phi == c.phi_max, "K-105：上限に入らず，当量比の上限にも一致しない（φ_t {phi}，{t} K）");
        assert!(phi == phi_prev || (phi - phi_prev).abs() <= 1e-9, "K-105：落ち着かない");
    }
    // 流れが無いサイクルを混ぜても前の値のまま進む
    let mut phi = 1.1;
    for k in 0..10 {
        phi = phi_target_update(&c, phi, if k % 2 == 0 { None } else { Some(c.t_lim) });
    }
    assert_eq!(phi, 1.1);
}

/// 長い試験（K-105．機関）：1 気筒（直噴，燃焼あり）で，上限を設定の当量比の運転の排気の温度の平均より 40 K 低く置くと，周期定常で上限に δT_ex の幅で入る．
/// 300 K 低く置くと，当量比が上限の値で留まる．
#[test]
fn long_k105_engine_exhaust_limit() {
    let p = OpPoint { rpm: 3000.0, load: 1.0 };
    let opt = OpOptions::default();
    let base = run_point(&|p: &OpPoint| single(p.rpm, ExhaustLimit::probe(1.0)), p, &opt).unwrap();
    let t_nat = base.t_ex.expect("排気の温度の平均");
    println!("K-105 機関：設定の当量比 1 の排気の温度の平均 {t_nat:.2} K（{} サイクル）", base.cycles);
    let (a, b) = std::thread::scope(|sc| {
        let h = sc.spawn(|| run_point(&|p: &OpPoint| single(p.rpm, ExhaustLimit { t_lim: t_nat - 300.0, ..ExhaustLimit::new(1.0) }), p, &opt).unwrap());
        (run_point(&|p: &OpPoint| single(p.rpm, ExhaustLimit { t_lim: t_nat - 40.0, ..ExhaustLimit::new(1.0) }), p, &opt).unwrap(), h.join().unwrap())
    });
    println!("K-105 機関 上限 −40 K：収束 {}（{} サイクル），φ_t {:?}，排気の温度の平均 {:?} K（上限 {:.2} K）", a.converged, a.cycles, a.phi_t, a.t_ex, t_nat - 40.0);
    println!("K-105 機関 上限 −300 K：収束 {}（{} サイクル），φ_t {:?}，排気の温度の平均 {:?} K（上限 {:.2} K）", b.converged, b.cycles, b.phi_t, b.t_ex, t_nat - 300.0);
    assert!(a.converged && (a.t_ex.unwrap() - (t_nat - 40.0)).abs() <= DT_EX, "K-105 機関：上限に δT_ex の幅で入らない");
    assert!(b.converged && b.phi_t == Some(1.3), "K-105 機関：当量比が上限の値で留まらない");
}

/// 測ること（S-16 の 1〜3．予測として記録．判定しない）：4 気筒の全負荷の排気の温度の平均，制御を入れたときの収束，1 気筒の当量比に対する傾き．
#[test]
#[ignore]
fn measure_exhaust_limit() {
    let inline4 = |rpm: f64, limit: ExhaustLimit| -> Result<System, SystemError> {
        let comb = Combustion { control: Some(IgnitionControl::default()), ..Default::default() };
        let mut e = Inline4::new(cylinder(comb, limit.phi_set), Y_AIR, Some(RealGas::default()));
        e.reactions = true;
        e.rpm = rpm;
        e.dynamics = Some(Dynamics::new(Dyno::Fixed));
        e.exhaust_limit = Some(limit);
        e.build()
    };
    let opt = OpOptions::default();
    std::thread::scope(|sc| {
        let mut hs = vec![];
        for rpm in [3000.0, 5000.0, 6000.0] {
            for control in [false, true] {
                hs.push(sc.spawn(move || {
                    let lim = if control { ExhaustLimit::new(1.0) } else { ExhaustLimit::probe(1.0) };
                    let r = run_point(&|p: &OpPoint| inline4(p.rpm, lim), OpPoint { rpm, load: 1.0 }, &opt).unwrap();
                    format!("4 気筒 {rpm:.0} rpm，制御 {control}：収束 {}（{} サイクル），排気の温度の平均 {:?} K，φ_t {:?}，軸トルク {:.1} N·m，BSFC {:?} g/kWh", r.converged, r.cycles, r.t_ex.map(|t| (t * 10.0).round() / 10.0), r.phi_t, r.torque, r.bsfc.map(|b| (b * 3.6e10).round() / 10.0))
                }));
            }
        }
        for phi in [1.0, 1.1, 1.2, 1.3] {
            hs.push(sc.spawn(move || {
                let r = run_point(&|p: &OpPoint| single(p.rpm, ExhaustLimit::probe(phi)), OpPoint { rpm: 3000.0, load: 1.0 }, &opt).unwrap();
                format!("1 気筒 3000 rpm，当量比 {phi}：排気の温度の平均 {:?} K，IMEP {:.4} MPa", r.t_ex.map(|t| (t * 10.0).round() / 10.0), r.imep[0] / 1e6)
            }));
        }
        for h in hs {
            println!("{}", h.join().unwrap());
        }
    });
}

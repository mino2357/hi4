//! 段階 4a の物理テスト（S-13：4 気筒の配列，点火の順序，気筒ごとの指標）．関数の名前は確かめることの番号（K-nn）か保存の検査で始める（長い試験は long_）．

mod common;
use hi4_core::thermo::RealGas;
use hi4_core::{steady_start, CamPhase, Combustion, CylinderConfig, CylinderWall, Geometry, Inline4, System, Valve, NY};
use std::f64::consts::PI;

const CYCLE: f64 = 4.0 * PI;
const EPS_CYC: f64 = 1e-3;

fn valve(open_deg: f64, lmax: f64, d: f64) -> Valve {
    Valve { theta_o: open_deg.to_radians(), duration: 240f64.to_radians(), lmax, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) }
}

fn cylinder(comb: Option<Combustion>) -> CylinderConfig {
    CylinderConfig { name: String::new(), geom: Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }, offset: 0.0, intake: valve(350.0, 0.009, 0.033), exhaust: valve(140.0, 0.009, 0.028), combustion: comb, wall: comb.map(|_| CylinderWall::default()), injection: None }
}

fn premixed(phi: f64) -> [f64; NY] {
    let g = RealGas::default();
    let f = phi / (g.af_st() + phi);
    [1.0 - f, f, 0.0, 0.0, 0.0, 0.0]
}

/// モータリング（燃焼なし，比熱が一定の気体，燃料の蒸気を含む予混合気を運ぶ）．
fn motoring() -> Inline4 {
    Inline4::new(cylinder(None), premixed(1.0), None)
}

/// 燃焼あり（全開，3000 rpm，予混合 φ 1，6 成分，反応あり）．
fn firing() -> Inline4 {
    let mut e = Inline4::new(cylinder(Some(Combustion::default())), premixed(1.0), Some(RealGas::default()));
    e.reactions = true;
    e
}

fn run_cycles(s: &mut System, n: usize) {
    let omega = 3000.0 * PI / 30.0;
    for _ in 0..n {
        s.step(CYCLE / omega).unwrap();
    }
}

fn series(s: &System) -> Vec<Vec<[f64; 2]>> {
    (0..4).map(|n| s.cylinder(n).cycle_series().map(|r| [r.imep, r.eta_v_atm]).collect()).collect()
}

#[test]
#[ignore]
fn tmp_timing() {
    std::thread::scope(|sc| {
        let a = sc.spawn(|| {
            let mut s = motoring().build().unwrap();
            let t0 = std::time::Instant::now();
            run_cycles(&mut s, 10);
            let x = series(&s);
            for n in 0..4 { println!("モータリング 気筒 {}：{:?}", n + 1, x[n].iter().map(|v| format!("{:.5} {:.5}", v[0] / 1e6, v[1])).collect::<Vec<_>>()); }
            println!("モータリング：10 サイクル {:.1} s，周期定常の始まり {:?}", t0.elapsed().as_secs_f64(), steady_start(&x, EPS_CYC));
        });
        let mut s = firing().build().unwrap();
        let t0 = std::time::Instant::now();
        run_cycles(&mut s, 3);
        let x = series(&s);
        for n in 0..4 { println!("燃焼 気筒 {}：{:?}", n + 1, x[n].iter().map(|v| format!("{:.5} {:.5}", v[0] / 1e6, v[1])).collect::<Vec<_>>()); }
        println!("燃焼：3 サイクル {:.1} s", t0.elapsed().as_secs_f64());
        a.join().unwrap();
    });
}

#[test]
#[ignore]
fn tmp_vacuum() {
    let mut s = firing().build().unwrap();
    let mut last = vec![];
    loop {
        let snap: Vec<String> = (5..10).map(|i| { let p = s.pipe(i); let n = p.config().area.len() - 1; format!("管 {i}：左 {:?} 右 {:?}", p.prim(0), p.prim(n - 1)) }).collect();
        match s.step_once(f64::INFINITY) {
            Ok(_) => last = snap,
            Err(e) => {
                println!("止まった {e:?}，θ {:.2}°", s.theta().to_degrees());
                for l in &last { println!("{l}"); }
                for k in 0..4 { let st = s.cylinder(k).state_now(); println!("気筒 {}：p {:.0} T {:.0}", k + 1, st.p, st.t_u); }
                println!("合流部 {:?}", s.junction_state(0));
                break;
            }
        }
    }
}

/// 試し：モータリングで，気筒の間の差（体積効率，IMEP / (最高圧力の大きさ)，10° ごとの筒内圧の差 / 最高圧力）と，大気の端の質量の出入り．
#[test]
#[ignore]
fn tmp_motoring_metrics() {
    std::thread::scope(|sc| {
        for f in [1.0, 0.5] {
            sc.spawn(move || {
                let t0 = std::time::Instant::now();
                let mut s = motoring().scaled(f).build().unwrap();
                let omega = 3000.0 * PI / 30.0;
                let mut out = String::new();
                for cyc in 0..12 {
                    let (mi0, mo0) = (s.pipe(0).end_inflow(true)[0], s.pipe(9).end_inflow(false)[0]);
                    let mut wave: Vec<Vec<(f64, f64)>> = vec![vec![]; 4];
                    let t_end = s.time() + CYCLE / omega;
                    while s.time() < t_end - 1e-12 {
                        s.step_once(t_end - s.time()).unwrap();
                        for n in 0..4 {
                            let th = (s.theta() - s.cylinder(n).cfg.offset).rem_euclid(CYCLE);
                            wave[n].push((th, s.cylinder(n).state_now().p));
                        }
                    }
                    let (mi, mo) = (s.pipe(0).end_inflow(true)[0] - mi0, -(s.pipe(9).end_inflow(false)[0] - mo0));
                    let at = |w: &Vec<(f64, f64)>, x: f64| {
                        let mut v: Vec<(f64, f64)> = w.clone();
                        v.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
                        let k = v.partition_point(|q| q.0 < x).clamp(1, v.len() - 1);
                        let (a, b) = (v[k - 1], v[k]);
                        a.1 + (b.1 - a.1) * (x - a.0) / (b.0 - a.0)
                    };
                    let pmax = wave[0].iter().map(|q| q.1).fold(0.0, f64::max);
                    let mut dw = 0.0_f64;
                    for j in 0..72 {
                        let x = (j as f64 * 10.0 + 5.0).to_radians();
                        for n in 1..4 {
                            dw = dw.max((at(&wave[n], x) - at(&wave[0], x)).abs() / pmax);
                        }
                    }
                    let r: Vec<_> = (0..4).map(|n| s.cylinder(n).last_cycle().unwrap()).collect();
                    let ev: Vec<f64> = r.iter().map(|x| x.eta_v_atm).collect();
                    let im: Vec<f64> = r.iter().map(|x| x.imep).collect();
                    let spread = |v: &Vec<f64>| v.iter().cloned().fold(f64::MIN, f64::max) - v.iter().cloned().fold(f64::MAX, f64::min);
                    out += &format!("  倍率 {f} サイクル {cyc}：体積効率の差 {:.2e}，IMEP の差 / p_max {:.2e}，波形の差 / p_max {:.2e}，出入りの差 / 入り {:.2e}\n", spread(&ev) / ev[0], spread(&im) / pmax, dw, (mi - mo) / mi);
                }
                println!("倍率 {f}：{:.1} s\n{out}", t0.elapsed().as_secs_f64());
            });
        }
    });
}

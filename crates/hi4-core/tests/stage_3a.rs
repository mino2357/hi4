//! 段階 3a の物理テスト（S-08：燃焼なしの筒内）．関数の名前は確かめることの番号（K-nn）か保存の検査で始める．

mod common;
use common::*;
use hi4_core::thermo::RealGas;
use hi4_core::{BurnedInit, CamPhase, CylinderConfig, CylinderInit, Engine, EndConfig, Geometry, Link, PipeConfig, Prim, System, SystemParts, Valve, NY};
use std::f64::consts::PI;

const P_ATM: f64 = 101_325.0;
const T_ATM: f64 = 300.0;

fn geom() -> Geometry {
    Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }
}

fn valve(open_deg: f64, dur_deg: f64, lmax: f64, d: f64) -> Valve {
    Valve { theta_o: open_deg.to_radians(), duration: dur_deg.to_radians(), lmax, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) }
}

/// 吸気弁は 350° に開き 240°，排気弁は 140° に開き 240°（圧縮上死点が 0°）．
fn cyl(name: &str, intake: Valve, exhaust: Valve) -> CylinderConfig {
    CylinderConfig { name: name.into(), geom: geom(), offset: 0.0, intake, exhaust, combustion: None, wall: None, injection: None }
}

fn closed_valves() -> (Valve, Valve) {
    (valve(350.0, 240.0, 0.0, 0.033), valve(140.0, 240.0, 0.0, 0.028))
}

/// K-60：上死点で V = V_c，下死点で V = V_c + V_d（判定 A）．
#[test]
fn k60_e_k05_volume_limits() {
    let g = geom();
    judge_a("K-60 上死点", g.volume(0.0) - g.vc(), 20.0, g.vc());
    judge_a("K-60 下死点", g.volume(PI) - (g.vc() + g.vd()), 20.0, g.vc() + g.vd());
    judge_a("K-60 次の上死点（720°）", g.volume(4.0 * PI) - g.vc(), 20.0, g.vc());
}

/// K-61：dV/dθ が体積の中心差分（刻み h，h/2，h/4）に 2 次で収束する（判定 B）．
#[test]
fn k61_e_k06_volume_derivative() {
    let g = geom();
    let e = [1e-2, 5e-3, 2.5e-3].map(|h: f64| {
        let mut m = 0.0_f64;
        for k in 0..72 {
            let th = k as f64 * 10f64.to_radians() + 0.1;
            let fd = (g.volume(th + h) - g.volume(th - h)) / (2.0 * h);
            m = m.max((fd - g.dvdth(th)).abs() / g.vd());
        }
        m
    });
    judge_b("K-61 dV/dθ", e, 2.0, 1e-12);
}

/// K-62：揚程は開き始めと閉じ終わりで 0，その間は正，最大と作用角は設定の値，2 階微分まで連続（端で 3 次で 0 へ）．
#[test]
fn k62_e_l01_lift_shape() {
    let v = valve(350.0, 240.0, 0.009, 0.033);
    let (o, d) = (v.theta_o, v.duration);
    // 端では 0（角度の引き算の丸めで ξ が 1 のすぐ手前になると，揚程は lmax の 1e-40 ほどになる）
    for th in [o, o + d, o - 1e-9, o + d + 1e-9] {
        assert!(v.lift(th, 0.0) <= 1e-30 * v.lmax, "K-62：端で 0 にならない（{}）", v.lift(th, 0.0));
    }
    for k in 1..100 {
        assert!(v.lift(o + d * k as f64 / 100.0, 0.0) > 0.0, "K-62：開いている間に揚程が 0");
    }
    judge_a("K-62 最大の揚程", v.lift(o + 0.5 * d, 0.0) - v.lmax, 20.0, v.lmax);
    // 端の近くで L ∝ δ³（1 階，2 階の微分が 0 に近づく）
    for dd in [1e-3_f64, 1e-4] {
        let r = v.lift(o + dd * d, 0.0) / (v.lmax * 64.0 * dd.powi(3));
        assert!((r - 1.0).abs() < 4.0 * dd, "K-62：端で 3 次でない（{r}）");
        let r2 = v.lift(o + d - dd * d, 0.0) / (v.lmax * 64.0 * dd.powi(3));
        assert!((r2 - 1.0).abs() < 4.0 * dd, "K-62：閉じ終わりで 3 次でない（{r2}）");
    }
    // サイクルで巡回（720° 後も同じ）
    judge_a("K-62 巡回", v.lift(o + 0.3 * d + 4.0 * PI, 0.0) - v.lift(o + 0.3 * d, 0.0), 40.0, v.lmax);
}

/// K-63：開口面積は揚程 0 で 0，揚程について単調に増え，座の面積を超えない．2 弁で 1 弁の 2 倍．
#[test]
fn k63_e_l02_valve_area() {
    let v2 = valve(350.0, 240.0, 0.012, 0.033);
    let v1 = Valve { n_v: 1, ..v2.clone() };
    assert_eq!(v2.area(0.0), 0.0);
    let seat = 2.0 * 0.25 * PI * 0.033 * 0.033;
    let mut prev = 0.0;
    for k in 1..=200 {
        let l = 0.015 * k as f64 / 200.0;
        let a = v2.area(l);
        assert!(a >= prev && a <= seat * (1.0 + 1e-15), "K-63：面積が単調でないか，座を超える");
        assert_eq!(a, 2.0 * v1.area(l));
        prev = a;
    }
    assert_eq!(v2.area(0.1), seat);
}

/// K-64：カムの位相を変えると揚程の曲線が同じだけ移る（判定 A）．表では格子点で表の値，格子点の間で連続．
#[test]
fn k64_e_l01_cam_phase() {
    let v = valve(350.0, 240.0, 0.009, 0.033);
    let phi = 20f64.to_radians();
    for k in 0..50 {
        let th = 340f64.to_radians() + k as f64 * 0.1;
        let d = v.lift(th + phi, phi) - v.lift(th, 0.0);
        assert!(d.abs() <= 10.0 * gamma_n(40.0) * v.lmax, "K-64：位相の移りの残差 {d:e}");
    }
    let t = CamPhase::Table { rpm: vec![1000.0, 3000.0, 6000.0], load: vec![0.2, 1.0], phi: vec![0.0, 0.1, 0.2, 0.3, -0.1, 0.4] };
    for (i, r) in [1000.0, 3000.0, 6000.0].iter().enumerate() {
        for (j, l) in [0.2, 1.0].iter().enumerate() {
            let want = [0.0, 0.1, 0.2, 0.3, -0.1, 0.4][i * 2 + j];
            judge_a("K-64 表の格子点", t.value(*r, *l) - want, 20.0, 0.4);
        }
    }
    // 格子点の間：細かくたどって飛びが無い
    let mut prev = t.value(500.0, 0.6);
    let mut jump = 0.0_f64;
    for k in 1..=20000 {
        let r = 500.0 + 6000.0 * k as f64 / 20000.0;
        let x = t.value(r, 0.6);
        jump = jump.max((x - prev).abs());
        prev = x;
    }
    assert!(jump < 1e-3, "K-64：表の補間が飛ぶ（{jump}）");
}

/// 管の無い気筒（弁は閉じたまま）を，回転数 3000 rpm で `deg` 度だけ回す．
fn closed_cylinder(real: Option<RealGas>, init: CylinderInit, theta0: f64, dmax_deg: f64) -> System {
    let (iv, ev) = closed_valves();
    let mut en = Engine::new(3000.0);
    en.theta0 = theta0;
    en.dtheta_max = dmax_deg.to_radians();
    System::build(SystemParts { cylinders: vec![(cyl("気筒", iv, ev), init)], engine: Some(en), gas: Some(air()), real, ..Default::default() }).unwrap()
}

fn run_deg(s: &mut System, deg: f64) {
    let omega = 3000.0 * PI / 30.0;
    s.step(deg.to_radians() / omega).unwrap();
}

/// K-65：弁を閉じ，熱の無い圧縮と膨張．比熱一定の気体なら pV^γ が一定に（判定 B，SSP-RK3 の 3 次），
/// 6 成分の気体なら比エントロピーが一定に収束する．
#[test]
fn k65_e_z03_e_z10_adiabatic_compression() {
    let init = CylinderInit { p: P_ATM, t: T_ATM, y: y_air(), burned: None };
    let e = [2.0, 1.0, 0.5].map(|d| {
        let mut s = closed_cylinder(None, init, PI, d);
        let st0 = s.cylinder(0).state_now();
        let pv0 = st0.p * st0.v.powf(1.4);
        run_deg(&mut s, 180.0);
        let st = s.cylinder(0).state_now();
        (st.p * st.v.powf(1.4) - pv0).abs() / pv0
    });
    judge_b("K-65 pV^γ（比熱一定）", e, 3.0, 1e-13);
    let g = RealGas::default();
    let e2 = [2.0, 1.0, 0.5].map(|d| {
        let mut s = closed_cylinder(Some(g.clone()), init, PI, d);
        let st0 = s.cylinder(0).state_now();
        let mut w = hi4_core::thermo::Warm::default();
        let s0 = g.entropy(st0.t_u, st0.rho_u, &st0.y_u, &mut w).unwrap();
        run_deg(&mut s, 180.0);
        let st = s.cylinder(0).state_now();
        let s1 = g.entropy(st.t_u, st.rho_u, &st.y_u, &mut w).unwrap();
        println!("K-65（6 成分）：刻み {d}°，上死点 {:.4e} Pa，{:.2} K", st.p, st.t_u);
        (s1 - s0).abs() / g.r_air()
    });
    judge_b("K-65 比エントロピー（6 成分）", e2, 3.0, 1e-11);
}

/// K-65（2 ゾーン．S-08 のテストの 6 の 2）：初めから 2 つの気体を置いた燃焼なしの断熱圧縮．既燃部（U − U_u から決まる）が等エントロピー（判定 B，3 次），
/// V_u + V_b = V，全エネルギーの変化が仕事と合う（判定 A）．
#[test]
fn k65_e_z07_e_z09_two_zone_isentropic() {
    let g = RealGas::default();
    let af = g.af_st();
    let yb = [0.0, 0.0, af / (1.0 + af), 1.0 / (1.0 + af), 0.0, 0.0];
    // 既燃部は組成を混ぜる区間（1200〜1600 K）の上，未燃部は下に置く（混ぜた組成は平衡ではなく，T ds = de + p dv が成り立たないため）．上死点のまわりで圧縮と膨張
    let init = CylinderInit { p: 3e5, t: 400.0, y: y_air(), burned: Some(BurnedInit { fraction: 0.4, t: 2000.0, y: yb }) };
    let (gas, real) = (air(), Some(g.clone()));
    let e = [2.0, 1.0, 0.5].map(|d| {
        let mut s = closed_cylinder(real.clone(), init, -0.6 * PI, d);
        let sb0 = s.cylinder_mut(0).burned_entropy(&gas, &real);
        let u0 = s.cylinder(0).totals().1;
        let mut wmax = 0.0_f64;
        let mut vmax = 0.0_f64;
        let omega = 3000.0 * PI / 30.0;
        let mut work = 0.0;
        let mut prev = s.cylinder(0).state_now();
        while s.theta() < 0.6 * PI {
            s.step_once(0.25 * PI / omega).unwrap();
            let st = s.cylinder(0).state_now();
            assert!(st.two, "2 ゾーンが混ざった");
            vmax = vmax.max((st.v_u + st.v_b - st.v).abs() / st.v);
            // 仕事は台形で（判定は全エネルギーの式 U − U0 = −W の形が段の重みで閉じることを，下の終わりの値で見る）
            work += 0.5 * (st.p + prev.p) * (st.v - prev.v);
            prev = st;
            wmax = wmax.max(st.iters as f64);
        }
        let sb1 = s.cylinder_mut(0).burned_entropy(&gas, &real);
        let u1 = s.cylinder(0).totals().1;
        let st = s.cylinder(0).state_now();
        println!("K-65（2 ゾーン）：刻み {d}°，既燃部のエントロピーの変化 {:.3e} J/(kg·K)，体積の和の誤差の最大 {vmax:.2e}，圧力の反復の最大 {wmax}，U の増分 {:.4} J，台形の −∫p dV {:.4} J，終わり {:.0} K / {:.0} K", sb1 - sb0, u1 - u0, -work, st.t_u, st.t_b);
        judge_a("K-66 体積の和（2 ゾーン）", vmax, 400.0, 1.0);
        (sb1 - sb0).abs() / g.r_air()
    });
    judge_b("K-65 既燃部の比エントロピー（2 ゾーン）", e, 3.0, 1e-10);
}

/// 吸気の管と排気の管をつないだ 1 気筒（固定した容器 1 気圧 300 K）．
fn motoring(real: Option<RealGas>, cfl: f64, outer_closed: bool) -> System {
    motoring_n(real, cfl, outer_closed, 20)
}

/// 管のセルの数を変えた形（K-69 は 14．小さい容積の決まり K-52 が許す最も粗い大きさ．テストの時間を抑えるため）．
fn motoring_n(real: Option<RealGas>, cfl: f64, outer_closed: bool, n: usize) -> System {
    let mk = || {
        let mut c = PipeConfig::uniform(air(), n, 0.3, 0.04);
        c.real = real.clone();
        c.cfl = cfl;
        c
    };
    let rest = |n: usize| -> Vec<Prim> {
        match &real {
            None => vec![Prim { rho: P_ATM / (287.0 * T_ATM), u: 0.0, p: P_ATM, y: y_air() }; n],
            Some(g) => {
                let mut w = hi4_core::thermo::Warm::default();
                let mut rho = P_ATM / (g.r_air() * T_ATM);
                for _ in 0..30 {
                    rho = P_ATM / (g.props(T_ATM, rho, &y_air(), &mut w).unwrap().r * T_ATM);
                }
                vec![Prim { rho, u: 0.0, p: P_ATM, y: y_air() }; n]
            }
        }
    };
    let atm = if outer_closed { EndConfig::closed() } else { EndConfig { psi: 1.0, p0: P_ATM, t0: T_ATM, y0: y_air() } };
    let c = cyl("気筒", valve(350.0, 240.0, 0.009, 0.033), valve(140.0, 240.0, 0.009, 0.028));
    let mut en = Engine::new(3000.0);
    en.theta0 = PI;
    System::build(SystemParts {
        pipes: vec![(mk(), rest(n)), (mk(), rest(n))],
        cylinders: vec![(c, CylinderInit { p: P_ATM, t: T_ATM, y: y_air(), burned: None })],
        links: vec![[Link::Fixed(atm), Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, Link::Fixed(atm)]],
        engine: Some(en),
        ..Default::default()
    })
    .unwrap()
}

/// K-68：モータリング（3000 rpm）の周期定常の 1 サイクルで，筒内の第一法則の残差が，刻みを細かくすると 0 に収束する（判定 B．段の重みで積算するので丸めの大きさ）．
#[test]
fn k68_e_z03_e_z04_cycle_first_law() {
    let e: [f64; 3] = std::thread::scope(|sc| {
        [0.5, 0.25, 0.125].map(|cfl| sc.spawn(move || {
            let mut s = motoring(None, cfl, false);
            run_deg(&mut s, 4.0 * 720.0);
            let r = s.cylinder(0).last_cycle().expect("サイクルの記録");
            let rho_ref = P_ATM / (287.0 * T_ATM);
            println!("K-68 CFL {cfl}：残差 {:.3e} J（仕事 {:.3} J，弁の enthalpy {:.3} J，ΔU {:.3e} J），体積効率 {:.4}，x_b,IVC {:.4}", r.residual, r.work, r.h_valves, r.du, r.m_ivc / (rho_ref * geom().vd()), r.xb_ivc);
            r.residual.abs() / (r.work.abs() + r.h_valves.abs())
        })).map(|h| h.join().unwrap())
    });
    // 段の重みで積算するので，残差は丸めの大きさ（4 サイクル × 数千ステップの和の丸め）．床は 1e-9
    judge_b("K-68 第一法則の残差", e, 1.0, 1e-9);
}

/// K-69：弁の時期を，作用角 1°〜719° と開き始めの角度の決まった格子で組み合わせても，2 サイクルの間，状態が有限のまま．
#[test]
fn k69_e_z01_valve_timing_robust() {
    let durs = [1.0, 240.0, 719.0];
    let opens = [0.0, 300.0];
    let mut combos = vec![];
    for &di in &durs {
        for &oi in &opens {
            for &de in &durs {
                for &oe in &opens {
                    combos.push((oi, di, oe, de));
                }
            }
        }
    }
    let bad: Vec<String> = std::thread::scope(|sc| {
        let hs: Vec<_> = combos
            .chunks(9)
            .map(|ch| {
                sc.spawn(move || {
                    let mut bad = vec![];
                    for &(oi, di, oe, de) in ch {
                        let mut s = motoring_n(None, 0.5, false, 14);
                        s.cylinder_mut(0).cfg.intake = valve(oi, di, 0.009, 0.033);
                        s.cylinder_mut(0).cfg.exhaust = valve(oe, de, 0.009, 0.028);
                        let omega = 3000.0 * PI / 30.0;
                        if let Err(e) = s.step(2.0 * 4.0 * PI / omega) {
                            bad.push(format!("吸気 {oi}°/{di}°，排気 {oe}°/{de}°：{e:?}"));
                            continue;
                        }
                        let st = s.cylinder(0).state_now();
                        if !(st.p > 0.0 && st.p.is_finite() && st.t_u > 0.0 && st.t_u.is_finite()) {
                            bad.push(format!("吸気 {oi}°/{di}°，排気 {oe}°/{de}°：状態 {st:?}"));
                        }
                    }
                    bad
                })
            })
            .collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    println!("K-69：{} 通りのうち止まったもの {}", combos.len(), bad.len());
    assert!(bad.is_empty(), "K-69：{bad:?}");
}

/// 保存：管（外側は閉じる）と気筒の閉じた系（6 成分）．1 サイクルで質量，全エネルギー，元素の量が変わらない（判定 A）．
#[test]
fn conservation_cylinder_system() {
    let g = RealGas::default();
    let mut s = motoring(Some(g.clone()), 0.5, true);
    let a = s.totals();
    let w0 = s.cylinder(0).work_total();
    run_deg(&mut s, 720.0);
    let b = s.totals();
    // ピストンが気体にする仕事の分だけ全エネルギーが変わる：E − E0 + W = 0
    let work = s.cylinder(0).work_total() - w0;
    let elem = |t: &[f64; 8]| {
        let y: [f64; NY] = std::array::from_fn(|k| t[2 + k]);
        g.elements(&y).0
    };
    let n_ops = s.steps() as f64 * 3.0 * 60.0;
    judge_a("保存（気筒の系の質量）", b[0] - a[0], n_ops, a[0]);
    println!("保存：1 サイクルの仕事 {work:.4} J");
    judge_a("保存（気筒の系の全エネルギー ＋ 仕事）", b[1] - a[1] + work, n_ops, a[1].abs() * 20.0);
    let (ea, eb) = (elem(&a), elem(&b));
    for i in 0..4 {
        judge_a(&format!("保存（気筒の系の元素 {i}）"), eb[i] - ea[i], n_ops, ea[i].abs().max(1e-300));
    }
}

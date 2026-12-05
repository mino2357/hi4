//! 段階 3e の物理テスト（S-12：ノックの指標と点火時期の制限）．関数の名前は確かめることの番号（K-nn）で始める（長い試験は long_）．

mod common;
use common::*;
use hi4_core::cylinder::ignition_delay;
use hi4_core::thermo::{RealGas, Warm};
use hi4_core::{ignition_update, CamPhase, Combustion, CylinderConfig, CylinderInit, CylinderWall, EndConfig, Engine, Geometry, IgnState, IgnitionControl, KnockObs, Link, PipeConfig, Prim, System, SystemParts, Valve, NY};
use std::f64::consts::PI;

const P_ATM: f64 = 101_325.0;
const CYCLE: f64 = 4.0 * PI;

fn geom() -> Geometry {
    Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }
}

fn valve(open_deg: f64, lmax: f64, d: f64) -> Valve {
    Valve { theta_o: open_deg.to_radians(), duration: 240f64.to_radians(), lmax, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) }
}

fn premixed(g: &RealGas, phi: f64) -> [f64; NY] {
    let f = phi / (g.af_st() + phi);
    [1.0 - f, f, 0.0, 0.0, 0.0, 0.0]
}

fn rho_pt(g: &RealGas, p: f64, t: f64, y: &[f64; NY]) -> f64 {
    let mut w = Warm::default();
    let mut rho = p / (g.r_air() * t);
    for _ in 0..60 {
        rho = p / (g.props(t, rho, y, &mut w).unwrap().r * t);
    }
    rho
}

fn cyl(comb: Combustion, lift: f64, wall: bool) -> CylinderConfig {
    CylinderConfig { name: "気筒".into(), geom: geom(), offset: 0.0, intake: valve(350.0, lift, 0.033), exhaust: valve(140.0, lift, 0.028), combustion: Some(comb), wall: wall.then(CylinderWall::default), injection: None }
}

/// K-83：弁を閉じ，回転を止めた（体積一定）断熱の筒内で，圧力と温度が一定のとき，指標が 1 に達する時刻が自着火の遅れ（E-Q01）に収束する（判定 B）．
#[test]
fn k83_e_q02_knock_integral() {
    let g = RealGas::default();
    let comb = Combustion::default();
    let build = || {
        let mut en = Engine::new(0.0);
        en.theta0 = 90f64.to_radians();
        System::build(SystemParts { cylinders: vec![(cyl(comb, 0.0, false), CylinderInit { p: 3.0e6, t: 850.0, y: premixed(&g, 1.0), burned: None })], engine: Some(en), real: Some(g.clone()), ..Default::default() }).unwrap()
    };
    let st = build().cylinder(0).state_now();
    let tau = ignition_delay(&comb, st.p, st.t_u);
    let e: [f64; 3] = [7.3, 14.6, 29.2].map(|k| {
        let mut s = build();
        let dt = tau / k;
        let (mut t, mut prev) = (0.0, 0.0);
        loop {
            s.step_once(dt).unwrap();
            let i = s.cylinder(0).knock_index();
            if i >= 1.0 {
                // 刻みの間を線形に補う（右辺が一定なら厳密）
                let t1 = t + dt * (1.0 - prev) / (i - prev);
                println!("K-83 刻み τ/{k}：I_K が 1 に達した時刻 {t1:.15e} s（τ_ig {tau:.15e} s．{:.0} K，{:.4} MPa）", st.t_u, st.p / 1e6);
                break (t1 - tau).abs() / tau;
            }
            (t, prev) = (t + dt, i);
        }
    });
    judge_b("K-83 指標が 1 に達する時刻", e, 3.0, 1e-13);
}

/// 作った応答（S-12 のテスト 2 の 1）：θ_50 = θ_ign + 20°，I_K,e = exp(a (θ_KL* − θ_ign))．
struct Plant {
    kl: f64,
    a: f64,
}

impl Plant {
    fn obs(&self, cmd: f64) -> KnockObs {
        KnockObs { cmd, theta_ign: cmd, theta_50: Some(cmd + 20f64.to_radians()), ik_e: (self.a * (self.kl - cmd)).exp(), burned: true }
    }
}

/// 制御を `n` サイクル回し，最後の指令と状態を返す．
fn drive(c: &IgnitionControl, st: &mut IgnState, plant: &Plant, mut cmd: f64, n: usize) -> f64 {
    for _ in 0..n {
        cmd = ignition_update(c, st, &plant.obs(cmd));
        assert!(cmd.is_finite() && cmd >= c.th_min && cmd <= c.th_max, "K-84：指令 {cmd} が上下限の外");
    }
    cmd
}

/// K-84（判定 C dth_ign．速い試験）：点火時期の制御を作った応答に当てる．ノックが起きる運転点では，指標が燃焼の終わりまで 1 に達しない最も進んだ時期に δθ_ign の幅で収束し，
/// 起きない運転点では MBT（ノックの探索に入らない）．限界が動けば追い，上限でも消えなければ上限に留まる．失火と 50 % に届かないサイクルでも出力は有限で上下限の中．
#[test]
fn k84_e_q03_ignition_control() {
    let c = IgnitionControl::default();
    let d = |x: f64| x.to_radians();
    let mbt = c.theta50 - d(20.0);
    let a = 1.0 / d(3.0); // 3° で e 倍
    // ノックの限界でのノックしない側：指令 θ で I_K,e < 1，θ − δθ_ign で I_K,e ≥ 1
    let at_limit = |p: &Plant, cmd: f64, name: &str| {
        let (i0, i1) = (p.obs(cmd).ik_e, p.obs(cmd - c.dth).ik_e);
        println!("K-84 {name}：指令 {:.3}°（限界 {:.3}°），I_K,e {i0:.4}，δθ_ign 進めると {i1:.4}", cmd.to_degrees(), p.kl.to_degrees());
        assert!(i0 < 1.0 && i1 >= 1.0, "K-84 {name}：限界のノックしない側に δθ_ign の幅で収束しない（指令 {:.3}°，限界 {:.3}°）", cmd.to_degrees(), p.kl.to_degrees());
    };
    // 1．ノックが起きる（限界は MBT より遅い）
    let mut st = IgnState::default();
    let mut p = Plant { kl: d(3.0), a };
    let mut cmd = drive(&c, &mut st, &p, d(-20.0), 30);
    at_limit(&p, cmd, "ノックが起きる運転点");
    // 2．限界が遅角の側へ動く（過給圧が上がった）
    p.kl = d(9.0);
    cmd = drive(&c, &mut st, &p, cmd, 30);
    at_limit(&p, cmd, "限界が遅角の側へ動いた");
    // 3．限界が進角の側へ戻る（余裕が続けば区間を開いて進める）
    p.kl = d(-5.0);
    cmd = drive(&c, &mut st, &p, cmd, 60);
    at_limit(&p, cmd, "限界が進角の側へ戻った");
    // 4．ノックが起きない（限界は MBT より進んでいる）：MBT に戻る
    p.kl = d(-30.0);
    cmd = drive(&c, &mut st, &p, cmd, 60);
    println!("K-84 ノックが起きない：指令 {:.4}°（MBT {:.4}°）", cmd.to_degrees(), mbt.to_degrees());
    assert!((cmd - mbt).abs() <= c.dth, "K-84：ノックが起きないのに MBT に収束しない");
    // 5．はじめからノックが起きない運転点では，ノックの探索に入らない
    let mut st2 = IgnState::default();
    let p2 = Plant { kl: d(-30.0), a };
    let cmd2 = drive(&c, &mut st2, &p2, d(-20.0), 10);
    assert!(st2.k.is_none() && (cmd2 - mbt).abs() <= c.dth, "K-84：MBT でノックしないのに探索に入った（{st2:?}）");
    // 5 の 2．MBT が今の指令より進んだ側にあり，ノックしない：数サイクルで MBT に行く（刻みずつ進めない）
    let mut st5 = IgnState::default();
    let p5 = Plant { kl: d(-60.0), a };
    let cmd5 = drive(&c, &mut st5, &p5, d(5.0), 3);
    assert!(st5.k.is_none() && (cmd5 - mbt).abs() <= c.dth, "K-84：MBT が進んだ側にあるのに 3 サイクルで届かない（{:.2}°）", cmd5.to_degrees());
    // 5 の 3．初めの過渡のノックの名残り（段階 4c の 4 気筒で，初めに上死点にいた気筒だけ 4° 遅い点火に張り付いた）：最初のサイクルだけ −20° でノックし，
    // その後の本当の限界は −23°（MBT は −37°）．古い θ_K を試し直して捨て，本当の限界のノックしない側に収束する
    let mut st6 = IgnState::default();
    let p6 = Plant { kl: d(-23.0), a: 1.0 / d(37.0) }; // 機関で測った傾き（3.7° で I が 1 割）に近い緩い応答
    let obs6 = |cmd: f64, first: bool| KnockObs { cmd, theta_ign: cmd, theta_50: Some(cmd + d(45.0)), ik_e: if first { 1.3 } else { (p6.a * (p6.kl - cmd)).exp() }, burned: true };
    let mut cmd6 = d(-20.0);
    for k in 0..30 {
        cmd6 = ignition_update(&c, &mut st6, &obs6(cmd6, k == 0));
    }
    let (i0, i1) = (obs6(cmd6, false).ik_e, obs6(cmd6 - c.dth, false).ik_e);
    println!("K-84 初めの過渡のノックの名残り：指令 {:.3}°（限界 −23°），I_K,e {i0:.4}，δθ_ign 進めると {i1:.4}", cmd6.to_degrees());
    assert!(i0 < 1.0 && i1 >= 1.0, "K-84：古い θ_K に張り付いた（指令 {:.3}°，本当の限界 −23°）", cmd6.to_degrees());
    // 6．最も遅い時期でもノックする：上限に留まる
    let mut st3 = IgnState::default();
    let p3 = Plant { kl: d(40.0), a };
    let cmd3 = drive(&c, &mut st3, &p3, d(-20.0), 40);
    assert_eq!(cmd3, c.th_max, "K-84：上限に留まらない");
    // 7．失火，遅れて燃えない，50 % に届かない，値が有限でない観測を混ぜても，出力は有限で上下限の中，状態は変わらない
    let mut st4 = IgnState::default();
    let p4 = Plant { kl: d(3.0), a };
    let mut cmd4 = drive(&c, &mut st4, &p4, d(-20.0), 30);
    let before = st4;
    for bad in [
        KnockObs { cmd: cmd4, theta_ign: cmd4, theta_50: None, ik_e: 0.1, burned: false },
        KnockObs { cmd: cmd4, theta_ign: cmd4, theta_50: None, ik_e: 2.0, burned: true },
        KnockObs { cmd: cmd4, theta_ign: f64::NAN, theta_50: Some(0.1), ik_e: f64::NAN, burned: true },
        KnockObs { cmd: f64::NAN, theta_ign: f64::NAN, theta_50: None, ik_e: f64::NAN, burned: false },
    ] {
        cmd4 = ignition_update(&c, &mut st4, &bad);
        assert!(cmd4.is_finite() && cmd4 >= c.th_min && cmd4 <= c.th_max, "K-84：失火の観測で指令が {cmd4}");
        assert_eq!(st4, before, "K-84：使えない観測で状態が変わった");
    }
}

/// 1 気筒と管（14 セル）．吸気の容器は `p_in` の当量比 1 の予混合気．
fn engine(comb: Combustion, p_in: f64) -> System {
    let g = RealGas::default();
    let y = premixed(&g, 1.0);
    let n = 14;
    let mk = || {
        let mut c = PipeConfig::uniform(air(), n, 0.3, 0.04);
        c.real = Some(g.clone());
        c.reactions = true;
        c
    };
    let rho_i = rho_pt(&g, p_in, 300.0, &y);
    let rho_e = rho_pt(&g, P_ATM, 300.0, &hi4_core::Y_AIR);
    let mut en = Engine::new(3000.0);
    en.theta0 = PI;
    let intake = Link::Fixed(EndConfig { psi: 1.0, p0: p_in, t0: 300.0, y0: y });
    let exhaust = Link::Fixed(EndConfig { psi: 1.0, p0: P_ATM, t0: 300.0, y0: hi4_core::Y_AIR });
    System::build(SystemParts {
        pipes: vec![(mk(), vec![Prim { rho: rho_i, u: 0.0, p: p_in, y }; n]), (mk(), vec![Prim { rho: rho_e, u: 0.0, p: P_ATM, y: hi4_core::Y_AIR }; n])],
        cylinders: vec![(cyl(comb, 0.009, true), CylinderInit { p: p_in, t: 330.0, y, burned: None })],
        links: vec![[intake, Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, exhaust]],
        engine: Some(en),
        ..Default::default()
    })
    .unwrap()
}

fn run_cycles(s: &mut System, n: usize) {
    let omega = 3000.0 * PI / 30.0;
    for _ in 0..n {
        s.step(CYCLE / omega).unwrap();
    }
}

/// K-147（判定 A）：ノックの指標を数える区切り x_K（E-Q02）．点火を固定した 1 気筒（ノックする運転点）で，
/// (1) x_K を，燃える割合 η_b より大きくすると（区切りの角度が燃焼の終わりを超える），記録する指標が x_K = 1 の値とビットまで同じ．
/// (2) x_K < 1 では，記録する指標は x_K = 1 の値より小さく（燃えた割合が x_K に達した角度で止まり，その後は増えない），小さい x_K ほど小さい．
/// (3) 「指標が 1 に達した角度での燃えた割合が x_K より小さい」ことと「記録する指標が 1 以上」が一致する．
/// 点火が固定なので，指標は筒内の状態に戻らない：最高圧力は，どの x_K でも同じ（区切りの角度が刻みの切れ目になる分の，離散化の誤差の大きさだけ動く）．
#[test]
fn k147_e_q02_knock_window() {
    let run = |x_k: f64| {
        let comb = Combustion { octane: 85.0, ignition: (-10f64).to_radians(), x_k, ..Default::default() };
        let mut s = engine(comb, 1.6 * P_ATM);
        run_cycles(&mut s, 3);
        s.cylinder(0).last_cycle().unwrap()
    };
    let xs = [1.0, 0.999, 0.99, 0.95, 0.9, 0.7, 0.5, 0.3, 0.1];
    let recs: Vec<_> = std::thread::scope(|sc| {
        let hs: Vec<_> = xs.iter().map(|&x| sc.spawn(move || run(x))).collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let base = recs[0];
    let cb = Combustion::default();
    let dtb = base.theta_e - base.theta_s;
    assert!(base.knock && base.ik_onset.is_finite() && base.eta_b > 0.99, "K-147：ノックする運転点になっていない（I_K,e {}，η_b {}）", base.ik_e, base.eta_b);
    // 指標が 1 に達した角度（ステップの終わりの値）と，その 1 ステップ前（刻みの上限 0.5°）での燃えた割合
    let xb_on = hi4_core::cylinder::wiebe_fraction(&cb, base.ik_onset, base.theta_s, dtb);
    let xb_before = hi4_core::cylinder::wiebe_fraction(&cb, base.ik_onset - 0.5f64.to_radians(), base.theta_s, dtb);
    println!("K-147：x_K = 1 の I_K,e {:.4}，指標が 1 に達した角度での燃えた割合 {xb_on:.4}（1 ステップ前 {xb_before:.4}），η_b {:.4}", base.ik_e, base.eta_b);
    let mut prev = f64::INFINITY;
    for (x, r) in xs.iter().zip(&recs) {
        println!("K-147 x_K {x}：I_K,e {:.6}，ノック {}，最高圧力 {:.6} MPa", r.ik_e, r.knock, r.p_max / 1e6);
        // 区切りの角度は時間の刻みの切れ目になるので，刻みの並びが変わる分（離散化の誤差の大きさ）だけ動く
        assert!((r.p_max / base.p_max - 1.0).abs() < 1e-4, "K-147：区切りが筒内の状態を変えた（x_K {x}：最高圧力 {} と {}）", r.p_max, base.p_max);
        if *x > base.eta_b {
            assert_eq!(r.ik_e.to_bits(), base.ik_e.to_bits(), "K-147：区切りが燃焼の終わりを超えるのに，指標が x_K = 1 の値と違う（x_K {x}）");
        } else {
            assert!(r.ik_e < prev && r.ik_e < base.ik_e, "K-147：区切りを早くしても指標が小さくならない（x_K {x}：{}，前 {prev}）", r.ik_e);
        }
        prev = r.ik_e;
        assert_eq!(r.knock, r.ik_e >= 1.0);
        // 同値：区切りが，指標が 1 に達した角度より後なら 1 以上．1 ステップ以上前なら 1 未満（その間の区切りは，刻みの幅の中なので判定しない）
        if *x >= xb_on {
            assert!(r.ik_e >= 1.0, "K-147：指標が 1 に達した後の区切りなのに，記録が 1 未満（x_K {x}）");
        } else if *x < xb_before {
            assert!(r.ik_e < 1.0, "K-147：指標が 1 に達する前の区切りなのに，記録が 1 以上（x_K {x}）");
        }
    }
    assert!(recs.iter().any(|r| r.ik_e < 1.0) && recs.iter().filter(|r| r.ik_e >= 1.0).count() >= 2, "K-147：区切りの両側を確かめていない");
    // 設定の誤り
    for bad in [0.0, -0.1, 1.5, f64::NAN] {
        let comb = Combustion { x_k: bad, ..Default::default() };
        let g = RealGas::default();
        let y = premixed(&g, 1.0);
        let r = System::build(SystemParts { cylinders: vec![(cyl(comb, 0.0, false), CylinderInit { p: P_ATM, t: 330.0, y, burned: None })], engine: Some(Engine::new(3000.0)), real: Some(g), ..Default::default() });
        assert!(r.is_err(), "K-147：x_K = {bad} を通した");
    }
}

/// 掃気の検査の系：1 気筒と管．吸気弁を 30° 早く開いて（320°），排気弁と同時に開く時期を作る．`closed` なら管の外の端を閉じる（保存の検査）．
fn scav_engine(scav: Option<hi4_core::cylinder::Scavenging>, closed: bool) -> System {
    let g = RealGas::default();
    let y = premixed(&g, 1.0);
    let n = 14;
    let mk = || {
        let mut c = PipeConfig::uniform(air(), n, 0.3, 0.04);
        c.real = Some(g.clone());
        c.reactions = true;
        c
    };
    let p_in = 1.6 * P_ATM;
    let rho_i = rho_pt(&g, p_in, 300.0, &y);
    let rho_e = rho_pt(&g, P_ATM, 300.0, &hi4_core::Y_AIR);
    let mut en = Engine::new(3000.0);
    en.theta0 = PI;
    let (intake, exhaust) = if closed { (Link::Fixed(EndConfig::closed()), Link::Fixed(EndConfig::closed())) } else { (Link::Fixed(EndConfig { psi: 1.0, p0: p_in, t0: 300.0, y0: y }), Link::Fixed(EndConfig { psi: 1.0, p0: P_ATM, t0: 300.0, y0: hi4_core::Y_AIR })) };
    let mut c = cyl(Combustion { ignition: (-5f64).to_radians(), ..Default::default() }, 0.009, true);
    c.intake = valve(320.0, 0.009, 0.033);
    System::build(SystemParts {
        pipes: vec![(mk(), vec![Prim { rho: rho_i, u: 0.0, p: p_in, y }; n]), (mk(), vec![Prim { rho: rho_e, u: 0.0, p: P_ATM, y: hi4_core::Y_AIR }; n])],
        cylinders: vec![(c, CylinderInit { p: p_in, t: 330.0, y, burned: None })],
        links: vec![[intake, Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, exhaust]],
        engine: Some(en),
        scavenging: scav,
        ..Default::default()
    })
    .unwrap()
}

/// K-150（判定 A）：掃気（E-Z15〜E-Z17）．式の検査（組成，比 enthalpy，0/0 の分岐，非負の上限）．
#[test]
fn k150_e_z15_e_z16_e_z17_scavenge_function() {
    use hi4_core::cylinder::{scavenge, ScavengeIn, Scavenging};
    use hi4_core::thermo::Warm;
    let g = RealGas::default();
    let h_at = |y: &[f64; NY], t: f64, p: f64| {
        let mut w = Warm::default();
        let rho = rho_pt(&g, p, t, y);
        let pr = g.props(t, rho, y, &mut w).unwrap();
        pr.e + pr.r * t
    };
    let (t, p, m) = (1000.0, 1.3e5, 5e-4);
    let fresh = premixed(&g, 0.0); // 空気だけ
    let f = 1.0 / (g.af_st() + 1.0);
    let burned = [0.0, 0.0, 1.0 - f, f, 0.0, 0.0];
    let mix = |xb: f64| -> [f64; NY] { std::array::from_fn(|k| (1.0 - xb) * fresh[k] + xb * burned[k]) };
    let inlet = ScavengeIn { mdot: 0.05, y: fresh, h: h_at(&fresh, 320.0, p) };
    // (4) x_b = 0，x_b = 1：組成は筒内のまま（0/0 にならない）
    for (name, y) in [("x_b = 0", fresh), ("x_b = 1", burned)] {
        let o = scavenge(&g, &Scavenging { beta: 1e6, sigma: 0.0 }, &y, t, p, m, 0.05, 1e-5, None).unwrap();
        assert!(o.y.iter().zip(&y).all(|(a, b)| a.to_bits() == b.to_bits()) && o.t == t && o.w == 0.0, "K-150：{name} で組成が変わった（{:?}）", o.y);
    }
    // β = 0，σ = 0：組成も温度もそのまま
    let y = mix(0.3);
    let o0 = scavenge(&g, &Scavenging::default(), &y, t, p, m, 0.05, 1e-5, Some(inlet)).unwrap();
    assert!(o0.y.iter().zip(&y).all(|(a, b)| a.to_bits() == b.to_bits()) && o0.t == t && o0.w == 0.0);
    // (3) β が大きい：出る気体は既燃ガスだけ（未燃の成分は 0，既燃の成分の和は 1）
    let ob = scavenge(&g, &Scavenging { beta: 1e6, sigma: 0.0 }, &y, t, p, m, 0.05, 1e-5, None).unwrap();
    assert!(ob.y[0] == 0.0 && ob.y[1] == 0.0, "K-150：β が大きいのに未燃の成分が出る（{:?}）", ob.y);
    judge_a("K-150 β 大：既燃の成分の和", ob.y[2] + ob.y[3] - 1.0, 4.0, 1.0);
    // β が中くらい：既燃の割合が (1 + β) 倍
    let o2 = scavenge(&g, &Scavenging { beta: 1.0, sigma: 0.0 }, &y, t, p, m, 0.05, 1e-5, None).unwrap();
    judge_a("K-150 β = 1：既燃の割合", o2.y[2] + o2.y[3] - 0.6, 8.0, 1.0);
    judge_a("K-150 β = 1：成分の和", o2.y[0] + o2.y[1] + o2.y[2] + o2.y[3] - 1.0, 8.0, 1.0);
    // 非負の上限：1 ステップに出る既燃ガス（ṁ_ex Δt x̃_b）が，筒内の量（m x_b）を超えない
    let y_small = mix(1e-4);
    for (m_ex, dt) in [(0.05, 1e-5), (0.5, 1e-3), (5.0, 1e-3)] {
        let o = scavenge(&g, &Scavenging { beta: 1e9, sigma: 0.0 }, &y_small, t, p, m, m_ex, dt, None).unwrap();
        let (out, have) = (m_ex * dt * (o.y[2] + o.y[3]), m * (y_small[2] + y_small[3]));
        println!("K-150 非負の上限（ṁ_ex {m_ex}，Δt {dt}）：1 ステップに出る既燃ガス {out:.4e} kg，筒内 {have:.4e} kg");
        assert!(out <= have * (1.0 + 1e-12) || o.y[2] + o.y[3] <= y_small[2] + y_small[3], "K-150：1 ステップに出る既燃ガスが筒内の量を超える");
    }
    // (5) σ：抜ける分 w の組成と比 enthalpy は吸気の値．容器の温度は筒内より低い
    for (sigma, m_ex) in [(0.3, 0.05), (1.0, 0.05), (1.0, 0.2)] {
        let sc = Scavenging { beta: 1.0, sigma };
        let o = scavenge(&g, &sc, &y, t, p, m, m_ex, 1e-5, Some(inlet)).unwrap();
        let w = (sigma * inlet.mdot / m_ex).min(1.0);
        judge_a(&format!("K-150 σ {sigma}：抜ける割合"), o.w - w, 4.0, 1.0);
        for k in 0..NY {
            judge_a(&format!("K-150 σ {sigma}：成分 {k}"), o.y[k] - ((1.0 - w) * o2.y[k] + w * fresh[k]), 8.0, 1.0);
        }
        let h_want = (1.0 - w) * o2.h + w * inlet.h;
        judge_a(&format!("K-150 σ {sigma}：比 enthalpy"), o.h - h_want, 16.0, o2.h.abs() + inlet.h.abs());
        // 容器の温度は，その組成で比 enthalpy が h_ex になる温度
        let back = h_at(&o.y, o.t, p);
        println!("K-150 σ {sigma}（ṁ_ex {m_ex}）：w {:.3}，容器の温度 {:.2} K（筒内 {t} K，吸気 320 K），h_ex {:.1} J/kg（その温度と組成から {:.1}）", o.w, o.t, o.h, back);
        assert!(o.t < t && o.t >= 320.0 - 1e-6, "K-150：容器の温度が，筒内と吸気の間にない（{}）", o.t);
        assert!((back - o.h).abs() <= 1e-6 * (o2.h.abs() + inlet.h.abs()), "K-150：容器の温度が h(T_ex, Y_ex) = h_ex を満たさない（{back} と {}）", o.h);
    }
    // 吸気が入っていない，排気が出ていない：抜けない
    for (m_in, m_ex) in [(0.0, 0.05), (-0.01, 0.05)] {
        let o = scavenge(&g, &Scavenging { beta: 0.0, sigma: 1.0 }, &y, t, p, m, m_ex, 1e-5, Some(ScavengeIn { mdot: m_in, ..inlet })).unwrap();
        assert!(o.w == 0.0 && o.t == t);
    }
    // 抜ける量の上限：筒内に無い成分は抜けない（筒内が既燃ガスだけなら w = 0）
    let o = scavenge(&g, &Scavenging { beta: 0.0, sigma: 1.0 }, &burned, t, p, m, 0.05, 1e-5, Some(inlet)).unwrap();
    assert_eq!(o.w, 0.0, "K-150：筒内に無い成分が抜けた");
}

/// K-150（判定 A）：掃気を入れた系．(1) β = σ = 0 を置いた系が，置かない系とビットまで同じ．(2) β と σ を入れても，質量，全エネルギー，元素が保存する．
/// (3) β = 10^6，σ = 1 で回しても，筒内と管のどの成分も負にならない．
#[test]
fn k150_e_z15_e_z16_e_z17_scavenge_system() {
    use hi4_core::cylinder::Scavenging;
    let g = RealGas::default();
    // (1) ビットまで同じ
    let run = |sc: Option<Scavenging>| {
        let mut s = scav_engine(sc, false);
        run_cycles(&mut s, 2);
        (s.totals(), s.cylinder(0).last_cycle().unwrap())
    };
    let ((a, ra), (b, rb)) = std::thread::scope(|sc| {
        let h = sc.spawn(|| run(Some(Scavenging::default())));
        (run(None), h.join().unwrap())
    });
    assert!(a.iter().zip(&b).all(|(x, y)| x.to_bits() == y.to_bits()) && ra.p_max.to_bits() == rb.p_max.to_bits(), "K-150：β = σ = 0 が，置かない系と違う");
    // (2) 保存（外の端を閉じる），(3) 非負（外の端を開く）
    let omega = 3000.0 * PI / 30.0;
    std::thread::scope(|scope| {
        for sc in [Scavenging { beta: 2.0, sigma: 0.3 }, Scavenging { beta: 1e6, sigma: 1.0 }] {
            let g = g.clone();
            scope.spawn(move || {
                let mut s = scav_engine(Some(sc), true);
                let a = s.totals();
                let (w0, q0) = (s.cylinder(0).work_total(), s.cylinder(0).heat_total());
                let mut min_y = f64::INFINITY;
                // 燃焼，排気，吸気弁と排気弁が同時に開く時期を通る 1.2 サイクル
                for _ in 0..432 {
                    s.step(2f64.to_radians() / omega).unwrap();
                    let st = s.cylinder(0).state_now();
                    min_y = st.y_u.iter().cloned().fold(min_y, f64::min);
                }
                let b = s.totals();
                let (work, heat) = (s.cylinder(0).work_total() - w0, s.cylinder(0).heat_total() - q0);
                let n_ops = s.steps() as f64 * 3.0 * 200.0;
                let name = format!("掃気 β {}，σ {}", sc.beta, sc.sigma);
                println!("K-150 {name}：仕事 {work:.3} J，壁への熱 {heat:.3} J，筒内の成分の最小 {min_y:.3e}，trapping ratio {:?}", s.cylinder(0).last_cycle().map(|r| r.tr));
                judge_a(&format!("K-150 保存（{name}の質量）"), b[0] - a[0], n_ops, a[0]);
                judge_a(&format!("K-150 保存（{name}のエネルギー）"), (b[1] - a[1]) + work + heat, n_ops, a[1].abs() + work.abs() + heat.abs());
                let elem = |t: &[f64; 8]| g.elements(&[t[2], 0.0, t[4], t[5] + t[3], t[6], t[7]]).0;
                let (ea, eb) = (elem(&a), elem(&b));
                for k in 0..4 {
                    judge_a(&format!("K-150 保存（{name}の元素 {k}）"), eb[k] - ea[k], n_ops, ea.iter().cloned().fold(0.0, f64::max));
                }
                assert!(min_y >= -1e-12, "K-150：{name} で筒内の成分が負になった（{min_y}）");
            });
        }
        // (3) 外の端を開いた運転（掃気が実際に起きる）：3 サイクル回して，筒内の成分が負にならず，排気へ出た組成に掃気が効いている
        scope.spawn(|| {
            let mut out = vec![];
            for sc in [None, Some(Scavenging { beta: 1e6, sigma: 1.0 })] {
                let mut s = scav_engine(sc, false);
                let mut min_y = f64::INFINITY;
                for _ in 0..1080 {
                    s.step(2f64.to_radians() / omega).unwrap();
                    min_y = s.cylinder(0).state_now().y_u.iter().cloned().fold(min_y, f64::min);
                    for i in 0..2 {
                        for c in 0..s.pipe(i).n() {
                            min_y = s.pipe(i).prim(c).y.iter().cloned().fold(min_y, f64::min);
                        }
                    }
                }
                let r = s.cylinder(0).last_cycle().unwrap();
                println!("K-150 外の端を開いた運転（{sc:?}）：成分の最小 {min_y:.3e}，残留ガスの割合 {:.4}，排気へ抜けた未燃の空気 {:.3} mg，trapping ratio {:.4}", r.xb_ivc, r.m_sc * 1e6, r.tr);
                assert!(min_y >= -1e-12, "K-150：成分が負になった（{sc:?}：{min_y}）");
                out.push(r);
            }
            assert!(out[1].m_sc > out[0].m_sc, "K-150：σ = 1 で，排気へ抜ける未燃の空気が増えない（掃気が働いていない）");
        });
    });
}

/// 長い試験（K-84．機関）：ノックが起きる運転点（吸気 `p_in`，オクタン価 `on`）で制御を入れて回し，収束した点火時期 θ* で I_K,e < 1，
/// θ* − δθ_ign に固定した運転で I_K,e ≥ 1．ノックが起きない運転点では，θ_50 が目標に δθ_ign の幅で合う．
#[test]
fn long_k84_engine_knock_limit() {
    let c = IgnitionControl::default();
    let knocky = Combustion { octane: 85.0, control: Some(c), ..Default::default() };
    let (p_in, n_ctl, n_fix) = (1.6 * P_ATM, 16, 6);
    let mut s = engine(knocky, p_in);
    run_cycles(&mut s, n_ctl);
    for r in s.cylinder(0).cycle_series() {
        println!("K-84 機関 サイクル {}：点火 {:.3}°，θ_50 {:?}，I_K,e {:.4}，ノック {}，IMEP {:.4} MPa", r.cycle, r.theta_ign.to_degrees(), r.theta_50.map(|x| x.to_degrees()), r.ik_e, r.knock, r.imep / 1e6);
    }
    let th = s.cylinder(0).burn_state().ign_cmd;
    let fixed = |ign: f64| {
        let comb = Combustion { octane: 85.0, ignition: ign, ..Default::default() };
        let mut s = engine(comb, p_in);
        run_cycles(&mut s, n_fix);
        s.cylinder(0).last_cycle().unwrap().ik_e
    };
    let (i0, i1) = std::thread::scope(|sc| {
        let h = sc.spawn(|| fixed(th - c.dth));
        (fixed(th), h.join().unwrap())
    });
    println!("K-84 機関：収束した点火 {:.3}°，固定した運転の I_K,e {i0:.4}，δθ_ign 進めると {i1:.4}", th.to_degrees());
    assert!(i0 < 1.0 && i1 >= 1.0, "K-84 機関：限界のノックしない側に δθ_ign の幅で収束しない");
}

/// 測ること（S-12 の 1，2）：ノックの限界の点火時期，θ_50，IMEP，I_K,e，収束までのサイクルの数（予測として記録．判定しない）．
#[test]
#[ignore]
fn measure_knock_limit() {
    let cases: Vec<(f64, f64)> = [1.0, 1.4, 1.8].iter().flat_map(|&p| [91.0, 95.0, 98.0].map(move |on| (p, on))).collect();
    std::thread::scope(|sc| {
        let hs: Vec<_> = cases
            .iter()
            .map(|&(p, on)| {
                sc.spawn(move || {
                    let comb = Combustion { octane: on, control: Some(IgnitionControl::default()), ..Default::default() };
                    let mut s = engine(comb, p * P_ATM);
                    run_cycles(&mut s, 16);
                    let rs: Vec<_> = s.cylinder(0).cycle_series().copied().collect();
                    let r = rs.last().unwrap();
                    let conv = rs.iter().rposition(|x| (x.theta_ign - r.theta_ign).abs() > IgnitionControl::default().dth).map(|k| k + 1).unwrap_or(0);
                    format!("吸気 {p} 気圧，オクタン価 {on}：点火 {:.2}°，θ_50 {:?}，I_K,e {:.4}，IMEP {:.4} MPa，未燃部が 1200 K を超えた {}，点火時期がこの幅に入ったサイクル {conv}", r.theta_ign.to_degrees(), r.theta_50.map(|x| (x.to_degrees() * 100.0).round() / 100.0), r.ik_e, r.imep / 1e6, s.cylinder(0).burn_state().hot_unburned)
                })
            })
            .collect();
        for h in hs {
            println!("{}", h.join().unwrap());
        }
    });
}

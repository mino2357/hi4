//! 段階 5g の物理テスト（S-26：スクロールを 1 次元の管にしたタービン）．関数の名前は確かめることの番号（K-nn）で始める．

mod common;
use common::*;
use hi4_core::thermo::RealGas;
use hi4_core::turbo::{isentropic_drop, turbine_efficiency, turbine_flow, Side};
use hi4_core::{EndConfig, Gas, Link, PipeConfig, Prim, Scroll, System, SystemError, SystemParts, Turbine, TurbineConfig, VolumeConfig, VolumeInit, Y_AIR};
use std::f64::consts::PI;

const P_ATM: f64 = 101_325.0;

fn rpm(n: f64) -> f64 {
    n * PI / 30.0
}

fn vol(name: &str, v: f64, p: f64, t: f64) -> (VolumeConfig, VolumeInit) {
    (VolumeConfig { name: name.into(), volume: v, wall: None }, VolumeInit { p, t, y: Y_AIR })
}

/// 1 次元のスクロールのタービン（入口の容積の番号は使わない）．
fn turb(outlet: usize, omega: f64) -> Turbine {
    Turbine { inlet: usize::MAX, inlet2: None, outlet, cfg: TurbineConfig::default(), omega }
}

/// スクロールの管（S-26 の手順 8 の形．長さ `len`，セル `n`）．比熱が一定の気体，摩擦と熱伝達なし．
fn scroll_pipe(len: f64, n: usize, p: f64, t: f64) -> (PipeConfig, Vec<Prim>) {
    let c = Scroll { length: len, n, ..Scroll::default() }.pipe(air());
    (c, vec![Prim { rho: p / (air().r * t), u: 0.0, p, y: y_air() }; n])
}

/// K-117，K-118 の系：固定した容器（よどみ `p0`，900 K）→ スクロールの管 → タービン（120 000 rpm）→ 大きな出口の容積（10 m³，100 kPa，800 K）．
fn reservoir_system(len: f64, n: usize, p0: f64) -> System {
    System::build(SystemParts {
        pipes: vec![scroll_pipe(len, n, P_ATM, 800.0)],
        volumes: vec![vol("出口", 10.0, 100e3, 800.0)],
        links: vec![[Link::Fixed(EndConfig { psi: 1.0, p0, t0: 900.0, y0: y_air() }), Link::Turbine { index: 0 }]],
        turbines: vec![turb(0, rpm(120e3))],
        ..Default::default()
    })
    .unwrap()
}

/// S-21 の準定常の形（入口のよどみの状態 `p03`，`t03`，出口の容積の状態）の流量と仕事率（比熱が一定の気体）．
fn quasi_steady(g: &Gas, c: &TurbineConfig, omega: f64, p03: f64, t03: f64, p4: f64, t4: f64) -> (f64, f64) {
    let (m, _) = turbine_flow(c, Side { p: p03, t: t03, r: g.r, gamma: g.gamma }, Side { p: p4, t: t4, r: g.r, gamma: g.gamma }).unwrap(); // E-T07，E-T10
    let dh = isentropic_drop(t03, p03, p4, g, None).unwrap();
    let (_, eta) = turbine_efficiency(c, 0.5 * c.d_t * omega, dh);
    (m, if m > 0.0 { eta * m * dh } else { 0.0 }) // E-T08
}

/// K-117（判定 B）：入口の状態が一定で，スクロールの摩擦と熱伝達が 0 のとき，定常の流量と仕事率が準定常の形の値に，格子の列（4，8，16 セル）で収束する．
#[test]
fn k117_e_t07_e_t08_steady_limit() {
    let g = air();
    let c = TurbineConfig::default();
    let mut em = [0.0; 3];
    let mut ep = [0.0; 3];
    for (k, &n) in [4usize, 8, 16].iter().enumerate() {
        let mut s = reservoir_system(0.15, n, 200e3);
        s.step(0.02).unwrap();
        let st = s.turbine_state(0);
        let o = s.volume_state(0);
        let (m, p) = quasi_steady(&g, &c, rpm(120e3), 200e3, 900.0, o.p, o.t);
        println!("K-117 {n} セル：流量 {:.6e}（準定常 {m:.6e}），仕事率 {:.6e}（準定常 {p:.6e}），膨張比 {:.5}", st.mdot, st.power, st.pi_t);
        // 定常になっていること：1 ms 進めても，準定常の形からのずれが変わらない（出口の容積はゆっくり満ちるので，流量そのものは少し動く）
        s.step(1e-3).unwrap();
        let (st1, o1) = (s.turbine_state(0), s.volume_state(0));
        let (m1, _) = quasi_steady(&g, &c, rpm(120e3), 200e3, 900.0, o1.p, o1.t);
        let (d0, d1) = (st.mdot / m - 1.0, st1.mdot / m1 - 1.0);
        println!("K-117 {n} セル：ずれ {d0:.6e}，1 ms 後 {d1:.6e}");
        assert!((d1 - d0).abs() <= 1e-3 * d0.abs().max(1e-9), "K-117：定常になっていない");
        em[k] = (st.mdot - m).abs() / m;
        ep[k] = (st.power - p).abs() / p;
    }
    judge_b("K-117 流量", em, 1.0, 1e-12);
    judge_b("K-117 仕事率", ep, 1.0, 1e-12);
}

/// 容器のよどみの圧力を正弦波で変えた運転の，3 周期目の 1 次元の形の仕事と，同じステップの値から求めた準定常の形の仕事．瞬時の (ṁ, π_t) の組も返す．
fn pulsating(len: f64, f: f64) -> (f64, f64, Vec<(f64, f64)>) {
    let g = air();
    let c = TurbineConfig::default();
    let p0 = |t: f64| 150e3 + 50e3 * (2.0 * PI * f * t).sin();
    let mut s = reservoir_system(len, 8, p0(0.0));
    let period = 1.0 / f;
    let (mut w_qs, mut w0) = (0.0, 0.0);
    let mut lp = vec![];
    while s.time() < 3.0 * period - 1e-15 {
        let t = s.time();
        if (t - 2.0 * period).abs() < 1e-15 || (w0 == 0.0 && t > 2.0 * period) {
            w0 = s.turbine_work();
        }
        let p = p0(t);
        s.set_fixed(0, true, EndConfig { psi: 1.0, p0: p, t0: 900.0, y0: y_air() }).unwrap();
        let (o0, t_end) = (s.volume_state(0), if t < 2.0 * period - 1e-15 { 2.0 * period } else { 3.0 * period });
        let dt = s.step_once(t_end - t).unwrap();
        if t >= 2.0 * period - 1e-15 {
            // 準定常の形：そのステップの容器の圧力（ステップの中で一定）と，出口の容積のステップの初めと終わりの平均
            let o1 = s.volume_state(0);
            let (_, pw) = quasi_steady(&g, &c, rpm(120e3), p, 900.0, 0.5 * (o0.p + o1.p), 0.5 * (o0.t + o1.t));
            w_qs += pw * dt;
            let st = s.turbine_state(0);
            lp.push((st.mdot, st.pi_t));
        }
    }
    (s.turbine_work() - w0, w_qs, lp)
}

/// K-118（判定 B）：入口の圧力を正弦波で変え，スクロールの長さを続けて半分にすると，1 周期の仕事が準定常の形の値に近づく．瞬時の流量と膨張比の組を記録する．
#[test]
fn k118_e_t08_pulsating_shorter_scroll() {
    let lens = [0.4, 0.2, 0.1, 0.05];
    let res: Vec<_> = std::thread::scope(|sc| lens.iter().map(|&l| sc.spawn(move || pulsating(l, 100.0))).collect::<Vec<_>>().into_iter().map(|h| h.join().unwrap()).collect());
    let mut e = vec![];
    for (l, (w, wq, lp)) in lens.iter().zip(&res) {
        let (mmin, mmax) = lp.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, x| (a.0.min(x.0), a.1.max(x.0)));
        println!("K-118 長さ {l} m：1 周期の仕事 {w:.6} J，準定常の形 {wq:.6} J，差 {:+.3e}，流量 {mmin:.4}〜{mmax:.4} kg/s，記録 {} 点", (w - wq) / wq, lp.len());
        assert!(lp.len() > 20 && lp.iter().all(|x| x.0.is_finite() && x.1.is_finite()), "K-118：瞬時の組が記録されていない");
        e.push((w - wq).abs() / wq);
    }
    judge_b("K-118 1 周期の仕事（0.4，0.2，0.1 m）", [e[0], e[1], e[2]], 1.0, 1e-12);
    judge_b("K-118 1 周期の仕事（0.2，0.1，0.05 m）", [e[1], e[2], e[3]], 1.0, 1e-12);
}

/// 閉じた系：入口の容積（1 L，250 kPa，1100 K）→ スクロールの管（既定の形．6 成分の気体，摩擦と熱伝達あり，初めは 80 kPa）→ タービン → 出口の容積（3 L，100 kPa，800 K）．
fn closed_system(a_in: f64, a_out: f64) -> System {
    let g = RealGas::default();
    let sc = Scroll { a_in, a_out, ..Scroll::default() };
    let mut c = sc.pipe(air());
    c.real = Some(g.clone());
    c.friction = Some(hi4_core::wall::Friction { kf: 1.0, f_re: 16.0 });
    c.heat = Some(hi4_core::wall::Heat { kh: 1.0, tw: 700.0 });
    let rho = 80e3 / (g.r_air() * 800.0);
    System::build(SystemParts {
        pipes: vec![(c, vec![Prim { rho, u: 0.0, p: 80e3, y: Y_AIR }; sc.n])],
        volumes: vec![vol("入口", 1e-3, 2.5 * P_ATM, 1100.0), vol("出口", 3e-3, P_ATM, 800.0)],
        links: vec![[Link::Volume { index: 0, psi: 1.0 }, Link::Turbine { index: 0 }]],
        turbines: vec![turb(1, rpm(150e3))],
        real: Some(g),
        ..Default::default()
    })
    .unwrap()
}

/// 保存（判定 A．S-26 のテストの 3）：逆流の時間を含む運転の間，質量と元素が変わらず，全エネルギーの変化が −∫P_t dt ＋ 管の壁から入った熱に合う．逆流の間の仕事率は 0．
#[test]
fn conservation_scroll_closed() {
    let g = RealGas::default();
    let mut s = closed_system(Scroll::default().a_in, Scroll::default().a_out);
    let a = s.totals();
    let (mut rev, mut fwd) = (0, 0);
    let n = 600;
    for _ in 0..n {
        s.step(1e-5).unwrap();
        let st = s.turbine_state(0);
        if st.mdot < 0.0 {
            rev += 1;
            assert_eq!(st.power, 0.0, "逆流で仕事率が 0 でない");
        } else {
            fwd += 1;
        }
    }
    let b = s.totals();
    let w = s.turbine_work();
    let q = s.pipe(0).wall_heat_total();
    println!("保存（1 次元のスクロール）：∫P_t dt {w:.4} J，壁から {q:.4} J，逆流 {rev}，順流 {fwd} ステップ，入口 {:.1} kPa，出口 {:.1} kPa", s.volume_state(0).p / 1e3, s.volume_state(1).p / 1e3);
    assert!(rev > 0 && fwd > 0 && w > 0.0 && q != 0.0, "逆流と順流の両方と，仕事と壁の熱を含んでいない");
    let n_ops = s.steps() as f64 * 3.0 * 200.0;
    judge_a("保存（質量）", b[0] - a[0], n_ops, a[0]);
    judge_a("保存（エネルギー + ∫P_t dt − 壁の熱）", (b[1] - a[1]) + w - q, n_ops, a[1].abs() + w + q.abs());
    let elem = |t: &[f64; 8]| g.elements(&[t[2], t[3], t[4], t[5], t[6], t[7]]).0;
    let (ea, eb) = (elem(&a), elem(&b));
    for k in 0..4 {
        judge_a(&format!("保存（元素 {k}）"), eb[k] - ea[k], n_ops, ea.iter().cloned().fold(0.0, f64::max));
    }
}

/// 境界のガード（S-26 のテストの 5）：細いスクロール（出口の断面積 3.5e-4 m²）で，入口のよどみ圧 400 kPa で管端が音速に達する運転と，逆流の始まりで，状態が有限で誤りを返さない．
#[test]
fn scroll_end_guards() {
    // 音速の流出：細い出口と高い入口の圧力
    let mut s = System::build(SystemParts {
        pipes: vec![{
            let (mut c, init) = scroll_pipe(0.15, 8, P_ATM, 800.0);
            // 隣の面の断面積の比は 1.2 以下（管の設定の決まり）なので，入口も細くする
            c.area = Scroll { a_in: 5.0e-4, a_out: 3.5e-4, ..Scroll::default() }.pipe(air()).area;
            (c, init)
        }],
        volumes: vec![vol("出口", 10.0, P_ATM, 800.0)],
        links: vec![[Link::Fixed(EndConfig { psi: 1.0, p0: 400e3, t0: 900.0, y0: y_air() }), Link::Turbine { index: 0 }]],
        turbines: vec![turb(0, rpm(120e3))],
        ..Default::default()
    })
    .unwrap();
    let mut mach: f64 = 0.0;
    for _ in 0..40 {
        s.step(2.5e-4).unwrap();
        let p = s.pipe(0);
        let b = p.boundary(false);
        let a = (air().gamma * b.p / b.rho).sqrt();
        mach = mach.max(b.u / a);
        let st = s.turbine_state(0);
        assert!(st.mdot.is_finite() && st.power.is_finite() && st.p_m.is_finite());
    }
    println!("境界のガード：管端の Mach 数の最大 {mach:.4}，流量 {:.4} kg/s", s.turbine_state(0).mdot);
    assert!(mach > 0.99, "管端が音速に達していない（{mach}）");
    // 逆流の始まり：6 成分の気体の閉じた系の初めの時間（管の中が出口より低い）を細かい刻みで
    let mut s = closed_system(5.0e-4, 3.5e-4);
    let mut seen = false;
    for _ in 0..400 {
        s.step(2e-6).unwrap();
        let st = s.turbine_state(0);
        assert!(st.mdot.is_finite() && st.p_m.is_finite());
        seen |= st.mdot < 0.0;
    }
    assert!(seen, "逆流を通っていない");
}

/// 4 気筒の過給の系（1 次元のスクロール）．
fn inline4_scroll(closed: bool) -> hi4_core::Inline4 {
    use hi4_core::{CamPhase, Combustion, CylinderConfig, CylinderWall, Dynamics, Dyno, Geometry, IgnitionControl, Inline4, Injection, TurboSetup, Valve};
    let g = RealGas::default();
    let valve = |o: f64, l: f64, d: f64| Valve { theta_o: o.to_radians(), duration: 240f64.to_radians(), lmax: l, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) };
    let comb = Combustion { control: Some(IgnitionControl::default()), ..Default::default() };
    let c = CylinderConfig { name: "気筒".into(), geom: Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }, offset: 0.0, intake: valve(350.0, 0.009, 0.033), exhaust: valve(140.0, 0.009, 0.028), combustion: Some(comb), wall: Some(CylinderWall::default()), injection: Some(Injection { phi_target: Some(1.0), ..Default::default() }) };
    let mut e = Inline4::new(c, Y_AIR, Some(g));
    e.reactions = true;
    e.dynamics = Some(Dynamics::new(Dyno::Fixed));
    e.turbo = Some(TurboSetup { scroll: Some(Scroll::default()), ..TurboSetup::default() });
    e.closed_ends = closed;
    e
}

/// 保存（判定 A．S-26 のテストの 4）：4 気筒の過給の系（1 次元のスクロール）の大気の端を閉じ，気筒 1 が燃える 100° の間で，
/// 全エネルギーの変化と軸の仕事の和が −W − Q_w − (1 − η_m)∫P_t dt に合う（スクロールの管は壁の熱を持たない）．
#[test]
fn conservation_inline4_scroll() {
    let g = RealGas::default();
    let mut e = inline4_scroll(true);
    e.theta0 = (-30f64).to_radians() + 4.0 * PI;
    let sp = e.scroll_pipe().expect("スクロールの管");
    let mut s = e.build().unwrap();
    let a = s.totals();
    let w0: f64 = (0..4).map(|n| s.cylinder(n).work_total()).sum();
    let q0: f64 = (0..4).map(|n| s.cylinder(n).heat_total()).sum();
    s.step(100f64.to_radians() / (3000.0 * PI / 30.0)).unwrap();
    let b = s.totals();
    let work: f64 = (0..4).map(|n| s.cylinder(n).work_total()).sum::<f64>() - w0;
    let heat: f64 = (0..4).map(|n| s.cylinder(n).heat_total()).sum::<f64>() - q0;
    let (ws, wt) = (s.shaft_work(), s.turbine_work());
    let st = s.turbine_state(0);
    println!("保存（4 気筒，1 次元のスクロール）：仕事 {work:.3} J，壁への熱 {heat:.3} J，軸の仕事 {ws:.4} J，∫P_t dt {wt:.4} J，スクロールの管 {sp}，流量 {:.4} kg/s，膨張比 {:.4}", st.mdot, st.pi_t);
    assert!(wt > 0.0, "タービンが仕事をしていない");
    assert_eq!(s.pipe(sp).wall_heat_total(), 0.0, "スクロールの管が壁の熱を持つ");
    let n_ops = s.steps() as f64 * 3.0 * 200.0;
    judge_a("保存（4 気筒，スクロールの質量）", b[0] - a[0], n_ops, a[0]);
    judge_a("保存（4 気筒，スクロールのエネルギー）", (b[1] - a[1]) + ws + work + heat + (1.0 - 0.95) * wt, n_ops, a[1].abs() + work.abs() + heat.abs());
    let elem = |t: &[f64; 8]| g.elements(&[t[2], 0.0, t[4], t[5] + t[3], t[6], t[7]]).0;
    let (ea, eb) = (elem(&a), elem(&b));
    for k in 0..4 {
        judge_a(&format!("保存（4 気筒，スクロールの元素 {k}）"), eb[k] - ea[k], n_ops, ea.iter().cloned().fold(0.0, f64::max));
    }
}

/// 設定の誤り（S-26 のテストの 6）．
#[test]
fn scroll_config_errors() {
    let build = |links: Vec<[Link; 2]>, turbines: Vec<Turbine>, pipes: usize| {
        System::build(SystemParts {
            pipes: (0..pipes).map(|_| scroll_pipe(0.15, 8, P_ATM, 800.0)).collect(),
            volumes: vec![vol("a", 1e-3, P_ATM, 800.0), vol("b", 1e-3, P_ATM, 800.0)],
            links,
            turbines,
            ..Default::default()
        })
    };
    let v = |i: usize| Link::Volume { index: i, psi: 1.0 };
    assert!(build(vec![[v(0), Link::Turbine { index: 0 }]], vec![turb(1, 1000.0)], 1).is_ok());
    let bad: Vec<Result<System, SystemError>> = vec![
        // 左の端
        build(vec![[Link::Turbine { index: 0 }, v(0)]], vec![turb(1, 1000.0)], 1),
        // 無いタービン
        build(vec![[v(0), Link::Turbine { index: 1 }]], vec![turb(1, 1000.0)], 1),
        // 同じタービンに 2 本
        build(vec![[v(0), Link::Turbine { index: 0 }], [v(0), Link::Turbine { index: 0 }]], vec![turb(1, 1000.0)], 2),
        // twin-scroll と 1 次元のスクロール
        build(vec![[v(0), Link::Turbine { index: 0 }]], vec![Turbine { inlet: 0, inlet2: Some(1), outlet: 1, cfg: TurbineConfig::default(), omega: 1000.0 }], 1),
        // 出口の容積が無い
        build(vec![[v(0), Link::Turbine { index: 0 }]], vec![turb(7, 1000.0)], 1),
    ];
    for r in bad {
        assert!(matches!(r, Err(SystemError::Config(_))), "設定の誤りを通した：{:?}", r.err());
    }
    // 4 気筒：twin-scroll と両方，スクロールの体積が入口の容積以上，長さが正でない
    let mk = |f: &dyn Fn(&mut hi4_core::TurboSetup)| {
        let mut e = inline4_scroll(false);
        f(e.turbo.as_mut().unwrap());
        e.build()
    };
    assert!(mk(&|_| {}).is_ok());
    for f in [&(|t: &mut hi4_core::TurboSetup| t.twin = true) as &dyn Fn(&mut hi4_core::TurboSetup), &|t| t.v_t3 = 0.1e-3, &|t| t.scroll = Some(Scroll { length: 0.0, ..Scroll::default() }), &|t| t.scroll = Some(Scroll { n: 2, ..Scroll::default() })] {
        assert!(matches!(mk(f), Err(SystemError::Config(_))));
    }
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

/// 測ること（S-26 の 1，2．予測として記録．判定しない）：K-118 の系（長さ 0.15 m）で周波数 50，100，200 Hz の流量と膨張比の輪の面積と仕事の差．
/// 6 成分の気体の K-117 の系での準定常の形との差（決めごとの 5）．
#[test]
#[ignore]
fn measure_scroll_pulsating() {
    for f in [50.0, 100.0, 200.0] {
        let (w, wq, lp) = pulsating(0.15, f);
        // 輪の面積 ∮ ṁ dπ_t（Gauss の公式．向きは正負で残す）と，膨張比の幅
        let area: f64 = lp.windows(2).map(|x| 0.5 * (x[0].0 + x[1].0) * (x[1].1 - x[0].1)).sum::<f64>() + 0.5 * (lp[0].0 + lp[lp.len() - 1].0) * (lp[0].1 - lp[lp.len() - 1].1);
        let (pmin, pmax) = lp.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, x| (a.0.min(x.1), a.1.max(x.1)));
        log_line("scroll.txt", &format!("脈動 {f} Hz（0.15 m）：1 周期の仕事 {w:.4} J，準定常の形 {wq:.4} J，差 {:+.3e}，輪の面積 {area:+.4e} kg/s，膨張比 {pmin:.3}〜{pmax:.3}", (w - wq) / wq));
    }
    // 6 成分の気体の K-117 の系（摩擦と熱伝達なし）
    let g = RealGas::default();
    for n in [8usize, 16, 32] {
        let mut c = Scroll { n, ..Scroll::default() }.pipe(air());
        c.real = Some(g.clone());
        let rho = P_ATM / (g.r_air() * 800.0);
        let mut s = System::build(SystemParts {
            pipes: vec![(c, vec![Prim { rho, u: 0.0, p: P_ATM, y: Y_AIR }; n])],
            volumes: vec![vol("出口", 10.0, 100e3, 800.0)],
            links: vec![[Link::Fixed(EndConfig { psi: 1.0, p0: 200e3, t0: 900.0, y0: Y_AIR }), Link::Turbine { index: 0 }]],
            turbines: vec![turb(0, rpm(120e3))],
            real: Some(g.clone()),
            ..Default::default()
        })
        .unwrap();
        s.step(0.02).unwrap();
        // 準定常の形：入口のよどみの状態（容器）を S-21 の手順で（凍結した γ，R は容器の温度の値）
        let mut w = hi4_core::thermo::Warm::default();
        let rho0 = 200e3 / (g.r_air() * 900.0);
        let pr = g.props(900.0, rho0, &Y_AIR, &mut w).unwrap();
        let gam = (pr.cv + pr.r) / pr.cv;
        let o = s.volume_state(0);
        let cfg = TurbineConfig::default();
        let (m, _) = turbine_flow(&cfg, Side { p: 200e3, t: 900.0, r: pr.r, gamma: gam }, Side { p: o.p, t: o.t, r: o.r, gamma: o.gamma }).unwrap();
        let st = s.turbine_state(0);
        log_line("scroll.txt", &format!("6 成分の気体（{n} セル）：流量 {:.6e}，準定常の形 {m:.6e}，差 {:+.3e}，膨張比 {:.5}", st.mdot, (st.mdot - m) / m, st.pi_t));
    }
}

/// 測ること（S-26 の 3．予測として記録．判定しない．重いので手で走らせる）：4 気筒（全負荷，目標 150 kPa）で 1 次元のスクロールと準定常の形の 10 サイクル．
#[test]
#[ignore]
fn measure_scroll_inline4() {
    std::thread::scope(|sc| {
        for rpm_e in [3000.0, 2000.0] {
            for one_d in [true, false] {
                sc.spawn(move || {
                    let mut e = inline4_scroll(false);
                    e.rpm = rpm_e;
                    if !one_d {
                        e.turbo.as_mut().unwrap().scroll = None;
                    }
                    let mut s = e.build().unwrap();
                    let t0 = std::time::Instant::now();
                    let w_omega = rpm_e * PI / 30.0;
                    for k in 1..=10 {
                        let w0 = s.turbine_work();
                        let last = k == 10;
                        let t_end = s.time() + 4.0 * PI / w_omega;
                        let mut lp = vec![];
                        while s.time() < t_end - 1e-12 {
                            s.step_once(t_end - s.time()).unwrap();
                            if last {
                                let st = s.turbine_state(0);
                                lp.push((st.mdot, st.pi_t));
                            }
                        }
                        let b = s.boost_series().last().copied();
                        let mut extra = String::new();
                        if last {
                            let area: f64 = lp.windows(2).map(|x| 0.5 * (x[0].0 + x[1].0) * (x[1].1 - x[0].1)).sum();
                            let (pmin, pmax) = lp.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, x| (a.0.min(x.1), a.1.max(x.1)));
                            extra = format!("，輪の面積 {area:+.4e} kg/s，膨張比 {pmin:.3}〜{pmax:.3}");
                        }
                        log_line(
                            "scroll_inline4.txt",
                            &format!(
                                "{rpm_e} rpm 1 次元 {one_d} サイクル {k}（{:.0} s）：過給圧 {:.2} kPa，{:.1} krpm，タービンの仕事 {:.3} J{extra}",
                                t0.elapsed().as_secs_f64(),
                                b.map_or(f64::NAN, |b| b.p_boost / 1e3),
                                b.map_or(f64::NAN, |b| b.omega * 30.0 / PI / 1e3),
                                s.turbine_work() - w0
                            ),
                        );
                    }
                });
            }
        }
    });
}

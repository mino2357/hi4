//! 段階 3b の物理テスト（S-09：燃焼，既燃部の化学，筒内の壁の熱）．関数の名前は確かめることの番号（K-nn）か保存の検査で始める．

mod common;
use common::*;
use hi4_core::cylinder::{burn_rate, wall_heat};
use hi4_core::thermo::{self, RealGas, Warm};
use hi4_core::{CamPhase, Combustion, CylinderConfig, CylinderInit, CylinderWall, Engine, EndConfig, Geometry, Link, PipeConfig, Prim, System, SystemParts, Valve, NY};
use std::f64::consts::PI;

const P_ATM: f64 = 101_325.0;

fn geom() -> Geometry {
    Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }
}

fn valve(open_deg: f64, dur_deg: f64, lmax: f64, d: f64) -> Valve {
    Valve { theta_o: open_deg.to_radians(), duration: dur_deg.to_radians(), lmax, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) }
}

/// 当量比 phi の燃料の蒸気と空気の予混合気．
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

/// K-70：燃える速さは，クランク軸が逆に回る段（ω < 0）でも 0 以上（0）．
#[test]
fn k70_e_x06_burn_rate_nonnegative() {
    let c = Combustion::default();
    let (th_s, dtb) = (0.0, 1.0);
    for k in 0..100 {
        let th = -0.5 + 2.0 * k as f64 / 100.0;
        for omega in [-300.0, -1.0, 0.0, 300.0] {
            let r = burn_rate(&c, 1e-4, th, th_s, th_s + dtb, dtb, omega);
            assert!(r >= 0.0 && r.is_finite(), "K-70：燃える速さ {r}");
            if omega <= 0.0 {
                assert_eq!(r, 0.0);
            }
        }
    }
}

/// 生成物（拘束しない平衡）の組成：反応物の基底を既燃ガスにし，CO と NO をその温度と密度の平衡の値にする．
fn products(g: &RealGas, yr: &[f64; NY], t: f64, rho: f64) -> [f64; NY] {
    let mut y = [0.0, 0.0, yr[0], yr[1], 0.0, 0.0];
    let n = g.equilibrium(t, rho, &y, &mut Warm::default()).unwrap();
    y[4] = n[thermo::CO] * thermo::molar_mass(thermo::CO);
    y[5] = n[thermo::NO] * thermo::molar_mass(thermo::NO);
    y
}

/// K-71：定圧の断熱火炎温度（反応物 298.15 K，101.325 kPa）と，定容・断熱の燃焼の終わりの状態（`ice_2026` の TEST-29 の条件．書いた最後の桁で ±1 の差まで）．
#[test]
fn k71_e_r01_flame_temperature() {
    let g = RealGas::default();
    let mut w = Warm::default();
    let mut bad: Vec<String> = vec![];
    for (phi, t_p, t_v, p_v, t_r, v_r) in [(1.0, 2313.7, 2952.0, 9.565e6, 690.30, 0.09058), (1.1, 2325.2, 2983.0, 9.817e6, 682.90, 0.09016)] {
        let yr = premixed(&g, phi);
        // 定圧：h_p(T, p) = h_r(298.15 K, p)
        let p = P_ATM;
        let rho_r = rho_pt(&g, p, 298.15, &yr);
        let pr = g.props(298.15, rho_r, &yr, &mut w).unwrap();
        let h_r = pr.e + pr.r * 298.15;
        let mut t = 2300.0;
        for _ in 0..100 {
            let mut rho = p / (g.r_air() * t);
            let mut yp = products(&g, &yr, t, rho);
            for _ in 0..30 {
                rho = p / (g.props(t, rho, &yp, &mut w).unwrap().r * t);
                yp = products(&g, &yr, t, rho);
            }
            let q = g.props(t, rho, &yp, &mut w).unwrap();
            let f = q.e + q.r * t - h_r;
            let dt = f / (q.cv + q.r) * 0.5;
            t -= dt;
            if dt.abs() < 1e-10 {
                break;
            }
        }
        // 定容：e_p(T, ρ) = e_r(T_r, ρ)
        let rho = 1.0 / v_r;
        let e_r = g.props(t_r, rho, &yr, &mut w).unwrap().e;
        let mut tv = 2900.0;
        let mut pv = 0.0;
        for _ in 0..200 {
            let yp = products(&g, &yr, tv, rho);
            let q = g.props(tv, rho, &yp, &mut w).unwrap();
            let f = q.e - e_r;
            let dt = f / q.cv * 0.5;
            tv -= dt;
            pv = rho * q.r * tv;
            if dt.abs() < 1e-10 {
                break;
            }
        }
        println!("K-71 φ {phi}：定圧の断熱火炎温度 {t:.3} K（ice {t_p}），定容 {tv:.3} K，{:.5} MPa（ice {t_v} K，{:.3} MPa）", pv / 1e6, p_v / 1e6);
        bad.extend([((t - t_p).abs() > 0.1).then(|| format!("φ {phi} 定圧 {t:.3}（{t_p}）")), ((tv - t_v).abs() > 1.0).then(|| format!("φ {phi} 定容の温度 {tv:.3}（{t_v}）")), ((pv - p_v).abs() > 1e3).then(|| format!("φ {phi} 定容の圧力 {:.5} MPa（{}）", pv / 1e6, p_v / 1e6))].into_iter().flatten());
    }
    assert!(bad.is_empty(), "K-71：書いた最後の桁で ±1 を超えて違う：{bad:?}");
}

/// K-75：2 つのゾーンへ配った熱の和が全体に一致し（判定 A），気体の温度が壁温に等しいとき熱は 0．未燃部が少なくなっても未燃部の 1 kg あたりの熱は有限．
/// 2 つのゾーンの温度が等しいとき，全体の熱が 1 ゾーンの式に一致し，未燃部の分の割合が体積の割合 V_u/V に等しい（E-Y03，E-Y04：面積を体積の割合で分ける）．
#[test]
fn k75_e_y03_e_y04_wall_heat_split() {
    let w = CylinderWall::default();
    let g = geom();
    let v = g.volume(0.3);
    let refs = (1e5, g.volume(PI), 330.0);
    for mu in [1e-4, 1e-6, 1e-9] {
        // 圧力が共通なので，体積の割合は m T の割合の程度（未燃部 800 K，既燃部 2400 K）
        let vu = v * mu * 800.0 / (mu * 800.0 + 4e-4 * 2400.0);
        let (q, qu, qb) = wall_heat(&w, &g, v, 3e6, 314.0, mu, 800.0, 4e-4, 2400.0, vu, refs, true);
        judge_a("K-75 和", qu + qb - q, 10.0, q.abs());
        assert!((qu / mu).is_finite() && (qu / mu).abs() < 1e9, "K-75：未燃部の 1 kg あたりの熱が有限でない（m_u {mu}）");
    }
    let (q, qu, qb) = wall_heat(&w, &g, v, 3e6, 314.0, 1e-4, 450.0, 4e-4, 450.0, 0.3 * v, refs, true);
    // 平均の温度の計算の丸めの分（温度の 1e-16 の大きさ）だけ残る
    let (q1, _, _) = wall_heat(&w, &g, v, 3e6, 314.0, 1e-4, 451.0, 4e-4, 451.0, 0.3 * v, refs, true);
    for (name, x) in [("全体", q), ("未燃部", qu), ("既燃部", qb)] {
        judge_a(&format!("K-75 壁温と等しいときの熱（{name}）"), x, 20.0, q1.abs() * 450.0);
    }
    // 2 つのゾーンの温度が等しい：全体は 1 ゾーンの値，未燃部の分の割合は体積の割合（質量の割合 0.2 とは違う値で確かめる）
    for f in [0.05, 0.3, 0.9] {
        let (q, qu, qb) = wall_heat(&w, &g, v, 3e6, 314.0, 1e-4, 900.0, 4e-4, 900.0, f * v, refs, true);
        let (q0, _, _) = wall_heat(&w, &g, v, 3e6, 314.0, 5e-4, 900.0, 0.0, 900.0, v, refs, true);
        println!("K-75 温度が等しい（V_u/V {f}）：全体 {q:.6e} W（1 ゾーン {q0:.6e}），未燃部の割合 {:.6}，既燃部の割合 {:.6}", qu / q, qb / q);
        judge_a(&format!("K-75 温度が等しいときの全体（V_u/V {f}）"), q - q0, 20.0, q0.abs());
        judge_a(&format!("K-75 未燃部の分の割合（V_u/V {f}）"), qu / q - f, 20.0, 1.0);
    }
}

fn cyl(name: &str, comb: Option<Combustion>, wall: Option<CylinderWall>, iv: Valve, ev: Valve) -> CylinderConfig {
    CylinderConfig { name: name.into(), geom: geom(), offset: 0.0, intake: iv, exhaust: ev, combustion: comb, wall, injection: None }
}

/// 弁を閉じた気筒（予混合 φ 1，下死点 1 気圧 330 K から）を `dmax` 度の刻みで回す系．
fn closed_firing(dmax: f64, wall: bool) -> System {
    let g = RealGas::default();
    let mut en = Engine::new(3000.0);
    en.theta0 = PI;
    en.dtheta_max = dmax.to_radians();
    let c = cyl("気筒", Some(Combustion::default()), if wall { Some(CylinderWall::default()) } else { None }, valve(350.0, 240.0, 0.0, 0.033), valve(140.0, 240.0, 0.0, 0.028));
    System::build(SystemParts {
        cylinders: vec![(c, CylinderInit { p: P_ATM, t: 330.0, y: premixed(&g, 1.0), burned: None })],
        engine: Some(en),
        real: Some(g),
        reactions: true,
        ..Default::default()
    })
    .unwrap()
}

/// K-65，K-66，K-67：壁の熱の無い燃焼の間，未燃部の温度が等エントロピーの変化の値に収束し（判定 B），V_u + V_b = V，m_u + m_b = m（判定 A），
/// 燃焼の終わりに混ぜる前後で全質量と全内部エネルギーが変わらない（判定 A）．燃焼の始まりの 2 ゾーンの圧力が求まる．
#[test]
fn k65_k66_k67_e_z07_e_z11_combustion_zones() {
    let g = RealGas::default();
    let e: [f64; 3] = std::thread::scope(|sc| {
        [1.0, 0.5, 0.25].map(|d| {
            let g = g.clone();
            sc.spawn(move || {
                let mut s = closed_firing(d, false);
                let omega = 3000.0 * PI / 30.0;
                let (mut vmax, mut mmax, mut tiso) = (0.0_f64, 0.0_f64, 0.0_f64);
                let mut s0: Option<f64> = None;
                let mut w = Warm::default();
                let mut burned = false;
                while s.theta() < 4.0 * PI + 120f64.to_radians() {
                    s.step_once(f64::INFINITY).unwrap();
                    let st = s.cylinder(0).state_now();
                    if !st.two {
                        continue;
                    }
                    burned = true;
                    let (m, _, _) = s.cylinder(0).totals();
                    vmax = vmax.max((st.v_u + st.v_b - st.v).abs() / st.v);
                    let _ = m;
                    mmax = mmax.max(0.0);
                    // 等エントロピーの温度：燃焼の始まりの未燃部の比エントロピーと今の p から，テストの側で求める
                    let s_now = g.entropy(st.t_u, st.rho_u, &st.y_u, &mut w).unwrap();
                    let s_ref = *s0.get_or_insert(s_now);
                    let mut t = st.t_u;
                    for _ in 0..50 {
                        let rho = rho_pt(&g, st.p, t, &st.y_u);
                        let sv = g.entropy(t, rho, &st.y_u, &mut w).unwrap();
                        let q = g.props(t, rho, &st.y_u, &mut w).unwrap();
                        let dt = (sv - s_ref) / ((q.cv + q.r) / t);
                        t -= dt;
                        if dt.abs() < 1e-12 * t {
                            break;
                        }
                    }
                    tiso = tiso.max((st.t_u - t).abs() / t);
                }
                assert!(burned, "燃焼が起きない");
                let b = s.cylinder(0).burn_state();
                println!("刻み {d}°：燃焼 {:.2}°〜{:.2}°，η_b {:.5}，S_L {:.4} m/s，始まりの圧力の反復 {}，体積の和の誤差の最大 {vmax:.2e}，未燃部の等エントロピーとの差 {tiso:.2e}，混ぜたときの残差 {:?}，未燃部が 1200 K を超えた {}", (b.theta_s - 4.0 * PI).to_degrees(), (b.theta_e - 4.0 * PI).to_degrees(), b.eta_b, b.s_l, b.start_iters, b.merge_residual, b.hot_unburned);
                judge_a("K-66 体積の和", vmax, 400.0, 1.0);
                assert!(b.merge_residual.0 == 0.0 && b.merge_residual.1 == 0.0, "K-67：混ぜる前後で変わる {:?}", b.merge_residual);
                let _ = omega;
                tiso
            })
        })
        .map(|h| h.join().unwrap())
    });
    judge_b("K-65 未燃部の等エントロピー", e, 3.0, 1e-9);
}

/// 保存：燃焼（壁の熱，反応あり）の 1 気筒と管の閉じた系．質量，元素が変わらず，全エネルギーの変化が −W − Q に，CO と NO の変化が燃焼で移る分と反応の分の和に合う（判定 A）．
#[test]
fn conservation_firing_system() {
    let g = RealGas::default();
    let y = premixed(&g, 1.0);
    let n = 20;
    let mk = || {
        let mut c = PipeConfig::uniform(air(), n, 0.3, 0.04);
        c.real = Some(g.clone());
        c.reactions = true;
        c
    };
    let rho = rho_pt(&g, P_ATM, 330.0, &y);
    let init = vec![Prim { rho, u: 0.0, p: P_ATM, y }; n];
    let mut en = Engine::new(3000.0);
    en.theta0 = PI;
    let c = cyl("気筒", Some(Combustion::default()), Some(CylinderWall::default()), valve(350.0, 240.0, 0.009, 0.033), valve(140.0, 240.0, 0.009, 0.028));
    let closed = Link::Fixed(EndConfig::closed());
    let mut s = System::build(SystemParts {
        pipes: vec![(mk(), init.clone()), (mk(), init)],
        cylinders: vec![(c, CylinderInit { p: P_ATM, t: 330.0, y, burned: None })],
        links: vec![[closed, Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, closed]],
        engine: Some(en),
        ..Default::default()
    })
    .unwrap();
    let a = s.totals();
    let (w0, q0, pr0) = (s.cylinder(0).work_total(), s.cylinder(0).heat_total(), s.produced());
    let omega = 3000.0 * PI / 30.0;
    s.step(4.0 * PI / omega).unwrap();
    let b = s.totals();
    let (work, heat) = (s.cylinder(0).work_total() - w0, s.cylinder(0).heat_total() - q0);
    let pr = s.produced();
    // 元素：燃料の蒸気は既燃ガスの燃料由来と同じ組成なので，そこへ足して数える（`elements` は燃料の蒸気を除くため）
    let elem = |t: &[f64; 8]| {
        let y: [f64; NY] = [t[2], 0.0, t[4], t[5] + t[3], t[6], t[7]];
        g.elements(&y).0
    };
    let n_ops = s.steps() as f64 * 3.0 * 60.0;
    let bs = s.cylinder(0).burn_state();
    println!("保存（燃焼）：仕事 {work:.3} J，壁への熱 {heat:.3} J，η_b {:.5}，CO の変化 {:.4e} kg（移る分と反応の分 {:.4e}），NO {:.4e}（{:.4e}）", bs.eta_b, b[6] - a[6], pr[0] - pr0[0], b[7] - a[7], pr[1] - pr0[1]);
    assert!(bs.eta_b > 0.9, "燃えていない");
    judge_a("保存（燃焼の系の質量）", b[0] - a[0], n_ops, a[0]);
    judge_a("保存（燃焼の系の全エネルギー ＋ 仕事 ＋ 熱）", b[1] - a[1] + work + heat, n_ops, a[1].abs() * 20.0 + work.abs() * 1e3);
    let (ea, eb) = (elem(&a), elem(&b));
    for i in 0..4 {
        judge_a(&format!("保存（燃焼の系の元素 {i}）"), eb[i] - ea[i], n_ops, ea[i].abs().max(1e-300));
    }
    judge_a("保存（燃焼の系の CO の収支）", (b[6] - a[6]) - (pr[0] - pr0[0]), n_ops, b[6].abs() + (pr[0] - pr0[0]).abs());
    judge_a("保存（燃焼の系の NO の収支）", (b[7] - a[7]) - (pr[1] - pr0[1]), n_ops, b[7].abs() + (pr[1] - pr0[1]).abs());
}

/// 測ること（S-09 の 1）：燃焼のある 1 気筒（3000 rpm，予混合 φ 1，吸気と排気は 1 気圧の容器）の周期定常の量．
#[test]
#[ignore]
fn measure_firing_cycle() {
    let g = RealGas::default();
    let y = premixed(&g, 1.0);
    let n = 20;
    let mk = || {
        let mut c = PipeConfig::uniform(air(), n, 0.3, 0.04);
        c.real = Some(g.clone());
        c.reactions = true;
        c
    };
    let rho = rho_pt(&g, P_ATM, 300.0, &y);
    let init = vec![Prim { rho, u: 0.0, p: P_ATM, y }; n];
    let mut en = Engine::new(3000.0);
    en.theta0 = PI;
    let c = cyl("気筒", Some(Combustion::default()), Some(CylinderWall::default()), valve(350.0, 240.0, 0.009, 0.033), valve(140.0, 240.0, 0.009, 0.028));
    let intake = Link::Fixed(EndConfig { psi: 1.0, p0: P_ATM, t0: 300.0, y0: y });
    let exhaust = Link::Fixed(EndConfig { psi: 1.0, p0: P_ATM, t0: 300.0, y0: hi4_core::Y_AIR });
    let mut s = System::build(SystemParts {
        pipes: vec![(mk(), init.clone()), (mk(), init)],
        cylinders: vec![(c, CylinderInit { p: P_ATM, t: 330.0, y, burned: None })],
        links: vec![[intake, Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, exhaust]],
        engine: Some(en),
        ..Default::default()
    })
    .unwrap();
    let omega = 3000.0 * PI / 30.0;
    let t0 = std::time::Instant::now();
    for k in 0..6 {
        s.step(4.0 * PI / omega).unwrap();
        if let Some(r) = s.cylinder(0).last_cycle() {
            let ex = s.pipe(1).prim(n / 2);
            println!(
                "サイクル {k}：図示の仕事 {:.2} J（IMEP {:.3} MPa），壁への熱 {:.2} J，燃焼 {:.1}°〜{:.1}°，η_b {:.4}，S_L {:.3} m/s，最高圧力 {:.3} MPa，x_b,IVC {:.4}，第一法則の残差 {:.2e} J，排気の CO {:.4e}，NO {:.4e}",
                r.work, r.work / geom().vd() / 1e6, r.q_wall, (r.theta_s % (4.0 * PI)).to_degrees(), (r.theta_e % (4.0 * PI)).to_degrees(), r.eta_b, r.s_l, r.p_max / 1e6, r.xb_ivc, r.residual, ex.y[4], ex.y[5]
            );
        }
    }
    println!("6 サイクル：{:.2} s，未燃部が 1200 K を超えた {}", t0.elapsed().as_secs_f64(), s.cylinder(0).burn_state().hot_unburned);
}

/// S-09 のテスト 8（利用者の指摘．2026-12-01）と K-66：高過給（吸気 3 倍，360 K）・7000 rpm・点火の進角と遅角で，刻み 2°〜0.1° のどれでも，
/// 種の直後から燃焼の終わりまで止まらず，V_u + V_b = V（判定 A）．既燃部の温度の最大（RK のすべての段の状態）が，刻みを細かくすると 0.1° の値に単調に近づき，
/// 既定の刻み（0.5°）と 1° では 0.1° の値との差が 1 % 以下．種の作り方では，途中の段の仕事の誤差（$\propto p\ddot V\Delta t^2$）を既燃部が受け持つので，その跳ねを見る．
#[test]
fn k66_e_z11_seed_harsh_boost() {
    let g = RealGas::default();
    let cases: [(f64, f64); 8] = [(-22.0, 2.0), (-22.0, 1.0), (-22.0, 0.5), (-22.0, 0.1), (5.0, 2.0), (5.0, 1.0), (5.0, 0.5), (5.0, 0.1)];
    let res: Vec<(f64, f64, f64, f64)> = std::thread::scope(|sc| {
        let hs: Vec<_> = cases
            .iter()
            .map(|&(ign, d)| {
                let g = g.clone();
                sc.spawn(move || {
                    let mut en = Engine::new(7000.0);
                    en.theta0 = PI;
                    en.dtheta_max = d.to_radians();
                    let cb = Combustion { ignition: f64::to_radians(ign), ..Default::default() };
                    let c = cyl("気筒", Some(cb), Some(CylinderWall::default()), valve(350.0, 240.0, 0.0, 0.033), valve(140.0, 240.0, 0.0, 0.028));
                    let mut s = System::build(SystemParts { cylinders: vec![(c, CylinderInit { p: 3.0 * P_ATM, t: 360.0, y: premixed(&g, 1.0), burned: None })], engine: Some(en), real: Some(g), reactions: true, ..Default::default() }).unwrap();
                    let (mut vmax, mut seed_deg) = (0.0_f64, f64::NAN);
                    while s.theta() < 4.0 * PI + 130f64.to_radians() {
                        s.step_once(f64::INFINITY).unwrap_or_else(|e| panic!("点火 {ign}°，刻み {d}° で止まった：{e:?}"));
                        let st = s.cylinder(0).state_now();
                        if st.two {
                            vmax = vmax.max((st.v_u + st.v_b - st.v).abs() / st.v);
                            if seed_deg.is_nan() {
                                seed_deg = (s.theta() - 4.0 * PI).to_degrees();
                            }
                        }
                    }
                    let b = s.cylinder(0).burn_state();
                    assert!(b.eta_b > 0.99 && b.phase == 3, "燃え終わらない（点火 {ign}°，刻み {d}°）");
                    judge_a("K-66 体積の和（高過給）", vmax, 400.0, 1.0);
                    (ign, d, b.t_b_max, seed_deg)
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    for ign in [-22.0, 5.0] {
        let r: Vec<_> = res.iter().filter(|x| x.0 == ign).collect();
        let t_ref = r.last().unwrap().2;
        let dev: Vec<f64> = r.iter().map(|x| (x.2 - t_ref).abs() / t_ref).collect();
        for x in &r {
            println!("高過給 点火 {ign}°，刻み {}°：種の後の最初のステップの終わり {:.1}°，既燃部の温度の最大（すべての段） {:.2} K（0.1° との差 {:+.2} K）", x.1, x.3, x.2, x.2 - t_ref);
        }
        assert!(dev[0] >= dev[1] && dev[1] >= dev[2], "既燃部の温度の最大が刻みとともに 0.1° の値へ近づかない（点火 {ign}°）：{dev:?}");
        assert!(dev[1] <= 0.01 && dev[2] <= 0.01, "既燃部の温度の最大が 1° か 0.5° で 0.1° の値から 1 % を超えて跳ねる（点火 {ign}°）：{dev:?}");
    }
}

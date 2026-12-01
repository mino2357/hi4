//! 段階 2b の物理テスト（S-06：合流部と分岐）．
//! 関数の名前は確かめることの番号（K-nn）か保存の検査で始める．判定は `docs/model/README.md` の A，B，C．

mod common;
use common::*;
use hi4_core::thermo::{RealGas, Warm};
use hi4_core::{EndConfig, JunctionConfig, Link, PipeConfig, Prim, System, VolumeConfig, VolumeInit, NY};
use std::f64::consts::PI;

const P_ATM: f64 = 101_325.0;
const T_ATM: f64 = 300.0;
const R: f64 = 287.0;
const G: f64 = 1.4;

fn uniform_init(n: usize, p: f64, t: f64) -> Vec<Prim> {
    vec![Prim { rho: p / (R * t), u: 0.0, p, y: y_air() }; n]
}

/// 合流部の形：向きを扱う形か，容積（体積）．
#[derive(Clone, Copy, Debug)]
enum Form {
    Directional,
    Volume(f64),
}

/// 管を合流部でつなぐ系．`ends` は管ごとの（合流部の側が左か，合流部から管へ向かう向き，外側のつなぎ先）．
fn joined(pipes: Vec<(PipeConfig, Vec<Prim>)>, ends: Vec<(bool, f64, Link)>, form: Form) -> System {
    let links: Vec<[Link; 2]> = ends
        .iter()
        .map(|&(jl, phi, outer)| {
            let j = match form {
                Form::Directional => Link::Junction { index: 0, phi },
                Form::Volume(_) => Link::Volume { index: 0, psi: 1.0 },
            };
            if jl { [j, outer] } else { [outer, j] }
        })
        .collect();
    match form {
        Form::Directional => System::with_junctions(pipes, vec![], vec![JunctionConfig::new("合流部")], links).unwrap(),
        Form::Volume(v) => System::new(pipes, vec![(VolumeConfig { name: "合流部".into(), volume: v, wall: None }, VolumeInit { p: P_ATM, t: T_ATM, y: y_air() })], links).unwrap(),
    }
}

/// 合流部へ入る向きを正とした，管の合流部の側の端の質量流量．
fn mdot_j(s: &System, pipe: usize, jl: bool) -> f64 {
    let (f, a) = s.pipe(pipe).end_flux_value(jl);
    if jl { -a * f.m } else { a * f.m }
}

/// K-53：1 本の管から同じ 2 本の管へ対称に分ける（φ = 0，±2π/3）．分かれた流量が等しい（判定 A．2 つの形）．
#[test]
fn k53_e_j02_symmetric_split() {
    let n = 50;
    for form in [Form::Directional, Form::Volume(3.0 * closed(n, 1.0).area[0] / n as f64)] {
        let src = Link::Fixed(EndConfig { psi: 1.0, p0: 1.3 * P_ATM, t0: T_ATM, y0: y_air() });
        let out = Link::Fixed(EndConfig { psi: 1.0, p0: P_ATM, t0: T_ATM, y0: y_air() });
        let mut s = joined(
            vec![(closed(n, 1.0), uniform_init(n, P_ATM, T_ATM)), (closed(n, 1.0), uniform_init(n, P_ATM, T_ATM)), (closed(n, 1.0), uniform_init(n, P_ATM, T_ATM))],
            vec![(false, 0.0, src), (true, 2.0 * PI / 3.0, out), (true, -2.0 * PI / 3.0, out)],
            form,
        );
        let a = (G * R * T_ATM).sqrt();
        s.step(20.0 / a).unwrap();
        let (m0, m1, m2) = (mdot_j(&s, 0, false), mdot_j(&s, 1, true), mdot_j(&s, 2, true));
        println!("K-53（{form:?}）：入る {m0:.6e}，出る {m1:.6e}，{m2:.6e} kg/s");
        assert!(m0 > 0.0 && m1 < 0.0, "K-53：流れの向き");
        judge_a(&format!("K-53 分かれた流量（{form:?}）"), m1 - m2, s.steps() as f64 * 3.0 * 100.0, m1.abs());
    }
}

/// K-54 の 1 回：断面積 A1 の管から来た小振幅のパルスの，反射と透過の振幅の比．
fn pulse_ratios(n: usize, d: [f64; 3], directional: bool) -> (f64, f64, f64) {
    let l = 1.0;
    let eps = 1e-5;
    let (rho0, a) = (P_ATM / (R * T_ATM), (G * R * T_ATM).sqrt());
    let w = 0.1;
    let pulse: Vec<Prim> = (0..n)
        .map(|i| {
            let x = (i as f64 + 0.5) * l / n as f64;
            let dp = eps * P_ATM * (-((x - 0.5) / w).powi(2)).exp();
            // 右へ進む単純波（等エントロピー）
            Prim { rho: rho0 * (1.0 + dp / P_ATM).powf(1.0 / G), u: dp / (rho0 * a), p: P_ATM + dp, y: y_air() }
        })
        .collect();
    let mk = |dd: f64| PipeConfig::uniform(air(), n, l, dd);
    let cfgs = [mk(d[0]), mk(d[1]), mk(d[2])];
    let bound: f64 = cfgs[0].area[0] * l / n as f64 + cfgs[1].area[0] * l / n as f64 + cfgs[2].area[0] * l / n as f64;
    let closed_end = Link::Fixed(EndConfig::closed());
    let form = if directional { Form::Directional } else { Form::Volume(bound) };
    let mut s = joined(
        vec![(cfgs[0].clone(), pulse), (cfgs[1].clone(), uniform_init(n, P_ATM, T_ATM)), (cfgs[2].clone(), uniform_init(n, P_ATM, T_ATM))],
        vec![(false, PI, closed_end), (true, PI / 2.0, closed_end), (true, -PI / 2.0, closed_end)],
        form,
    );
    s.step(1.0 / a).unwrap();
    // 反射は管 0，透過は管 1，2 の，大きさが最大の値（符号つき）
    let peak = |k: usize| {
        let mut b = 0.0_f64;
        for i in 0..n {
            let v = s.pipe(k).prim(i).p - P_ATM;
            if v.abs() > b.abs() {
                b = v;
            }
        }
        b / (eps * P_ATM)
    };
    (peak(0), peak(1), peak(2))
}

/// K-54：反射の比 $(A_1 - A_2 - A_3)/(A_1 + A_2 + A_3)$，透過の比 $2A_1/(A_1 + A_2 + A_3)$ に収束する（判定 B，次数 1．2 つの形）．
#[test]
fn k54_e_j02_pulse_reflection() {
    let d = [0.04, 0.03, 0.05];
    let ar: Vec<f64> = d.iter().map(|x| x * x).collect();
    let sum: f64 = ar.iter().sum();
    let (rr, tt) = ((ar[0] - ar[1] - ar[2]) / sum, 2.0 * ar[0] / sum);
    for directional in [true, false] {
        let res = [100, 200, 400].map(|n| pulse_ratios(n, d, directional));
        for (k, name, exact) in [(0, "反射", rr), (1, "透過（管 1）", tt), (2, "透過（管 2）", tt)] {
            let e = res.map(|r| ([r.0, r.1, r.2][k] - exact).abs());
            println!("K-54（向きを扱う {directional}）{name}：{:.6} {:.6} {:.6}（式 {exact:.6}）", [res[0].0, res[0].1, res[0].2][k], [res[1].0, res[1].1, res[1].2][k], [res[2].0, res[2].1, res[2].2][k]);
            judge_b(&format!("K-54 {name}（向きを扱う {directional}）"), e, 1.0, 1e-9);
        }
    }
}

/// K-55：容積による合流部を通る定常の流れ（流れ込む管の Mach 数 0.2 の近く）の全圧の損失が，流れ込む側の動圧の 1 倍に収束する（判定 B）．
#[test]
fn k55_e_v02_volume_junction_loss() {
    // 3 つの格子はスレッドで並べて走らせる
    let e: [f64; 3] = std::thread::scope(|sc| [25, 50, 100].map(|n| sc.spawn(move || {
        let src = Link::Fixed(EndConfig { psi: 0.5, p0: 1.25 * P_ATM, t0: T_ATM, y0: y_air() });
        let out = Link::Fixed(EndConfig { psi: 0.5, p0: P_ATM, t0: T_ATM, y0: y_air() });
        let bound = 2.0 * closed(n, 1.0).area[0] / n as f64;
        let mut s = joined(vec![(closed(n, 1.0), uniform_init(n, 1.1 * P_ATM, T_ATM)), (closed(n, 1.0), uniform_init(n, 1.1 * P_ATM, T_ATM))], vec![(false, 0.0, src), (true, PI, out)], Form::Volume(4.0 * bound));
        let a = (G * R * T_ATM).sqrt();
        // 定常に達したら止める（上限は 300 L/a．全圧の損失の比の 10 L/a ごとの変化が 1e-12 以下）
        let ratio_of = |s: &System| {
            let w = s.pipe(0).prim(n - 1);
            let dynp = 0.5 * w.rho * w.u * w.u;
            (w.p + dynp - s.volume_state(0).p) / dynp
        };
        let (mut t, mut prev) = (0.0, f64::NAN);
        while t < 300.0 / a {
            s.step(10.0 / a).unwrap();
            t += 10.0 / a;
            let r = ratio_of(&s);
            if (r - prev).abs() <= 1e-12 {
                break;
            }
            prev = r;
        }
        println!("K-55（{n} セル）：{:.0} L/a で定常", t * a);
        let w = s.pipe(0).prim(n - 1);
        let pv = s.volume_state(0).p;
        let dynp = 0.5 * w.rho * w.u * w.u;
        let mach = w.u / (G * w.p / w.rho).sqrt();
        let ratio = (w.p + dynp - pv) / dynp;
        println!("K-55（{n} セル）：Mach {mach:.4}，全圧の損失 / 動圧 {ratio:.8}");
        (ratio - 1.0).abs()
    })).map(|h| h.join().unwrap()));
    judge_b("K-55 全圧の損失 / 動圧", e, 1.0, 1e-9);
}

/// 当量比 1 の既燃ガス．
fn burned(g: &RealGas) -> [f64; NY] {
    let af = g.af_st();
    [0.0, 0.0, af / (1.0 + af), 1.0 / (1.0 + af), 0.0, 0.0]
}

fn real_init(g: &RealGas, n: usize, p: f64, t: f64, y: [f64; NY]) -> Vec<Prim> {
    let mut w = Warm::default();
    let mut rho = p / (g.r_air() * t);
    for _ in 0..50 {
        rho = p / (g.props(t, rho, &y, &mut w).unwrap().r * t);
    }
    vec![Prim { rho, u: 0.0, p, y }; n]
}

/// 保存：向きを扱う合流部に 3 本の閉じた管（6 成分，反応あり）．圧力の差で流れが行き来し，枝の向きが何度も入れ替わる運転で，
/// 系の全体の質量，全エネルギー，元素，CO と NO の収支が変わらず（判定 A），合流部の解き方が一度も止まらない．
/// 長い試験（普段の verify では走らせない．npm run verify:long）．合流部の保存は，普段は review3 の `conservation_junction_loss_above_dynamic` で確かめる．
#[test]
fn long_conservation_junction_reversing() {
    let g = RealGas::default();
    let n = 50;
    let mk = || {
        let mut c = PipeConfig::uniform(air(), n, 0.5, 0.04);
        c.real = Some(g.clone());
        c.reactions = true;
        c
    };
    let closed_end = Link::Fixed(EndConfig::closed());
    let mut s = System::with_junctions(
        vec![(mk(), real_init(&g, n, 3e5, 1500.0, burned(&g))), (mk(), real_init(&g, n, 1e5, 300.0, y_air())), (mk(), real_init(&g, n, 1.5e5, 400.0, y_air()))],
        vec![],
        vec![JunctionConfig::new("合流部")],
        vec![[closed_end, Link::Junction { index: 0, phi: PI }], [Link::Junction { index: 0, phi: PI / 3.0 }, closed_end], [Link::Junction { index: 0, phi: -PI / 3.0 }, closed_end]],
    )
    .unwrap();
    let a = s.totals();
    let mut steps = 0.0;
    while s.time() < 0.03 {
        s.step_once(f64::INFINITY).expect("合流部の解き方が止まった");
        steps += 1.0;
    }
    let b = s.totals();
    let elem = |t: &[f64; 8]| {
        let y: [f64; NY] = std::array::from_fn(|k| t[2 + k]);
        g.elements(&y).0
    };
    let (ea, eb) = (elem(&a), elem(&b));
    let n_ops = steps * 3.0 * (3.0 * n as f64 + 16.0);
    judge_a("保存（合流部の系の質量）", b[0] - a[0], n_ops, a[0]);
    judge_a("保存（合流部の系の全エネルギー）", b[1] - a[1], n_ops, a[1].abs().max(b[1].abs()) * 20.0);
    for i in 0..4 {
        judge_a(&format!("保存（合流部の系の元素 {i}）"), eb[i] - ea[i], n_ops, ea[i].abs().max(1e-300));
    }
    let pr = s.produced();
    judge_a("保存（合流部の系の CO の収支）", b[6] - a[6] - pr[0], n_ops, b[6].abs() + pr[0].abs());
    judge_a("保存（合流部の系の NO の収支）", b[7] - a[7] - pr[1], n_ops, b[7].abs() + pr[1].abs());
    let (pj, hj, st) = s.junction_state(0);
    println!("合流部：p_J {pj:.1} Pa，H_J {hj:.1} J/kg，記録 {st:?}，ステップ {steps}");
    assert!(st.flips >= 4, "枝の向きの入れ替わりが少ない（{}）", st.flips);
}

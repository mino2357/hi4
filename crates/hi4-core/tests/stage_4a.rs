//! 段階 4a の物理テスト（S-13：4 気筒の配列，点火の順序，気筒ごとの指標）．関数の名前は確かめることの番号（K-nn）か保存の検査で始める（長い試験は long_）．

mod common;
use common::*;
use hi4_core::thermo::RealGas;
use hi4_core::{firing_offsets, steady_start, CamPhase, Combustion, CylinderConfig, CylinderWall, Geometry, Inline4, System, Valve, NY};
use std::f64::consts::PI;

const CYCLE: f64 = 4.0 * PI;
const EPS_CYC: f64 = 1e-3;
const OMEGA: f64 = 3000.0 * PI / 30.0;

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
    for _ in 0..n {
        s.step(CYCLE / OMEGA).unwrap();
    }
}

/// K-90：点火の順序から位相（判定 A）．回した系で，圧縮上死点と点火が時系列で気筒 1 → 3 → 4 → 2 の順に 180° おきに来る．
#[test]
fn k90_e_k03_firing_order() {
    let d = |x: f64| x.to_radians();
    let off = firing_offsets([1, 3, 4, 2]).unwrap();
    for (n, want) in [0.0, 540.0, 180.0, 360.0].iter().enumerate() {
        judge_a(&format!("K-90 気筒 {} の位相", n + 1), off[n] - d(*want), 4.0, CYCLE);
    }
    let off2 = firing_offsets([1, 2, 4, 3]).unwrap();
    for (n, want) in [0.0, 180.0, 540.0, 360.0].iter().enumerate() {
        judge_a(&format!("K-90 1–2–4–3 の気筒 {} の位相", n + 1), off2[n] - d(*want), 4.0, CYCLE);
    }
    assert!(firing_offsets([1, 1, 4, 2]).is_none() && firing_offsets([0, 3, 4, 2]).is_none(), "K-90：並べ替えでない順序を受け付けた");
    // 回した系：燃料の無い気体（点火はするが失火）で 1 サイクル．点火の時刻と，弁が閉じた間の体積の最小（圧縮上死点）の時刻を集める
    let mut e = Inline4::new(cylinder(Some(Combustion::default())), hi4_core::Y_AIR, Some(RealGas::default()));
    e.theta0 = d(10.0);
    let mut s = e.build().unwrap();
    let mut events: Vec<(f64, usize, &str)> = vec![];
    let mut prev: Vec<(f64, f64)> = (0..4).map(|n| (s.cylinder(n).burn_state().ign_next, s.cylinder(n).state_now().v)).collect();
    let mut falling = [false; 4];
    while s.theta() < e.theta0 + CYCLE + d(30.0) {
        s.step_once(f64::INFINITY).unwrap();
        for n in 0..4 {
            let (ign, v) = (s.cylinder(n).burn_state().ign_next, s.cylinder(n).state_now().v);
            if ign > prev[n].0 {
                events.push((s.theta(), n + 1, "点火"));
            }
            // 圧縮上死点：体積が減っていて増えに変わり，そのとき筒内の圧力が大気の 5 倍より高い（排気上死点と分ける）
            if falling[n] && v > prev[n].1 && s.cylinder(n).state_now().p > 5.0 * 101_325.0 {
                events.push((s.theta(), n + 1, "圧縮上死点"));
            }
            falling[n] = v < prev[n].1;
            prev[n] = (ign, v);
        }
    }
    for kind in ["点火", "圧縮上死点"] {
        let ev: Vec<(f64, usize)> = events.iter().filter(|x| x.2 == kind).map(|x| (x.0, x.1)).collect();
        println!("K-90 {kind}：{:?}", ev.iter().map(|x| format!("気筒 {} {:.1}°", x.1, x.0.to_degrees())).collect::<Vec<_>>());
        let order: Vec<usize> = ev.iter().map(|x| x.1).collect();
        assert!(order.len() >= 4, "K-90：{kind}が 4 つそろわない");
        let pos = [1usize, 3, 4, 2].iter().position(|&c| c == order[0]).unwrap();
        for (k, &c) in order.iter().enumerate() {
            assert_eq!(c, [1, 3, 4, 2][(pos + k) % 4], "K-90：{kind}の順序が 1–3–4–2 でない：{order:?}");
        }
        for w in ev.windows(2) {
            assert!(((w[1].0 - w[0].0) - d(180.0)).abs() <= d(1.0), "K-90：{kind}の間隔が 180° でない");
        }
    }
}

/// 1 サイクル回し，気筒ごとに（気筒のクランク角，筒内圧）を集める．
fn sample_cycle(s: &mut System) -> Vec<Vec<(f64, f64)>> {
    let mut wave = vec![vec![]; 4];
    let t_end = s.time() + CYCLE / OMEGA;
    while s.time() < t_end - 1e-12 {
        s.step_once(t_end - s.time()).unwrap();
        for (n, w) in wave.iter_mut().enumerate() {
            w.push(((s.theta() - s.cylinder(n).cfg.offset).rem_euclid(CYCLE), s.cylinder(n).state_now().p));
        }
    }
    for w in wave.iter_mut() {
        w.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    }
    wave
}

fn at(w: &[(f64, f64)], x: f64) -> f64 {
    let k = w.partition_point(|q| q.0 < x).clamp(1, w.len() - 1);
    let (a, b) = (w[k - 1], w[k]);
    a.1 + (b.1 - a.1) * (x - a.0) / (b.0 - a.0)
}

/// K-91，K-92 の判定：気筒 2〜4 が気筒 1 と ε_cyc 以内で合い，大気の端の出入りが ε_cyc 以内で合う．
fn check_symmetry_balance(s: &mut System, name: &str) {
    let g = RealGas::default();
    let (a_in, a_out) = (s.pipe(0).end_inflow(true), s.pipe(9).end_inflow(false));
    let wave = sample_cycle(s);
    let (b_in, b_out) = (s.pipe(0).end_inflow(true), s.pipe(9).end_inflow(false));
    let r: Vec<_> = (0..4).map(|n| s.cylinder(n).last_cycle().unwrap()).collect();
    let pmax: Vec<f64> = wave.iter().map(|w| w.iter().map(|q| q.1).fold(0.0, f64::max)).collect();
    let mut dw = 0.0_f64;
    for j in 0..72 {
        let x = (j as f64 * 10.0 + 5.0).to_radians();
        for n in 1..4 {
            dw = dw.max((at(&wave[n], x) - at(&wave[0], x)).abs() / pmax[0]);
        }
    }
    let mut worst = [0.0_f64; 3];
    for n in 1..4 {
        worst[0] = worst[0].max((r[n].eta_v_atm - r[0].eta_v_atm).abs() / r[0].eta_v_atm);
        worst[1] = worst[1].max((r[n].imep - r[0].imep).abs() / pmax[0]);
        worst[2] = worst[2].max((pmax[n] - pmax[0]).abs() / pmax[0]);
    }
    println!("K-91 {name}：体積効率 {:?}，IMEP {:?} MPa，最高圧力 {:?} MPa", r.iter().map(|x| format!("{:.6}", x.eta_v_atm)).collect::<Vec<_>>(), r.iter().map(|x| format!("{:.5}", x.imep / 1e6)).collect::<Vec<_>>(), pmax.iter().map(|x| format!("{:.4}", x / 1e6)).collect::<Vec<_>>());
    println!("K-91 {name}：差の最大 体積効率 {:.2e}，IMEP / 最高圧力 {:.2e}，最高圧力 {:.2e}，10° ごとの筒内圧 {:.2e}", worst[0], worst[1], worst[2], dw);
    assert!(worst.iter().all(|&x| x <= EPS_CYC) && dw <= EPS_CYC, "K-91 {name}：気筒の間の差が ε_cyc を超える");
    // K-92：入った量（吸気の大気の端から管へ）と出た量（排気管から大気の端へ）
    let m_in = b_in[0] - a_in[0];
    let m_out = -(b_out[0] - a_out[0]);
    let comp = |a: &[f64], b: &[f64], sg: f64| -> [f64; NY] { std::array::from_fn(|k| sg * (b[3 + k] - a[3 + k])) };
    let (y_in, y_out) = (comp(&a_in, &b_in, 1.0), comp(&a_out, &b_out, -1.0));
    // 元素：燃料の蒸気は既燃ガスの燃料由来と同じ組成なので，そこへ足して数える
    let elem = |y: &[f64; NY]| g.elements(&[y[0], 0.0, y[2], y[3] + y[1], y[4], y[5]]).0;
    let (e_in, e_out) = (elem(&y_in), elem(&y_out));
    println!("K-92 {name}：入った質量 {m_in:.6e} kg，出た質量 {m_out:.6e} kg，差 / 入り {:.2e}", (m_in - m_out) / m_in);
    assert!((m_in - m_out).abs() <= EPS_CYC * m_in, "K-92 {name}：質量の出入りが合わない");
    for i in 0..4 {
        if e_in[i].abs() > 0.0 {
            assert!((e_in[i] - e_out[i]).abs() <= EPS_CYC * e_in[i].abs(), "K-92 {name}：元素 {i} の出入りが合わない（{} と {}）", e_in[i], e_out[i]);
        }
    }
}

/// K-91，K-92（判定 C eps_cyc．速い試験）：既定の寸法のモータリングを 10 サイクル回した後の 1 サイクルで，気筒 2〜4 が気筒 1 を位相だけずらしたものと合い，
/// 大気の端から入った質量と出た質量，C，H，O，N の原子の数が合う．
#[test]
fn k91_k92_e_k03_e_v01_symmetry_balance() {
    let mut s = motoring().build().unwrap();
    run_cycles(&mut s, 10);
    check_symmetry_balance(&mut s, "モータリング");
}

/// 長い試験（K-91，K-92）：燃焼あり（全開，3000 rpm）で周期定常にした後．
#[test]
fn long_k91_k92_firing_symmetry_balance() {
    let mut s = firing().build().unwrap();
    for k in 0..30 {
        run_cycles(&mut s, 1);
        let x: Vec<Vec<[f64; 2]>> = (0..4).map(|n| s.cylinder(n).cycle_series().map(|r| [r.imep, r.eta_v_atm]).collect()).collect();
        if let Some(st) = steady_start(&x, EPS_CYC) {
            println!("K-91 燃焼：周期定常の始まりはサイクル {st}（{} サイクル回した）", k + 1);
            break;
        }
    }
    check_symmetry_balance(&mut s, "燃焼");
}

/// K-93：周期定常の始まりの判定が定義どおり（作った系列）．
#[test]
fn k93_e_a01_e_a08_steady_start() {
    let conv = |a: f64, k: usize| a * (1.0 + 0.5 * 0.5f64.powi(k as i32));
    let mk = |f: &dyn Fn(usize) -> [f64; 2]| -> Vec<[f64; 2]> { (0..20).map(f).collect() };
    // 収束する系列：差 0.25·0.5^k·a ≤ 1e-3·a となる最初の k
    let s1 = mk(&|k| [conv(1.2e6, k), conv(0.95, k)]);
    let want = (1..20).find(|&k| (conv(1.0, k) - conv(1.0, k - 1)).abs() <= EPS_CYC * conv(1.0, k)).unwrap();
    assert_eq!(steady_start(&vec![s1.clone(); 4], EPS_CYC), Some(want), "K-93：収束する系列");
    // 交互：始まらない
    let alt = mk(&|k| [if k % 2 == 0 { 1.2e6 } else { 1.21e6 }, 0.95]);
    assert_eq!(steady_start(&[s1.clone(), s1.clone(), alt, s1.clone()], EPS_CYC), None, "K-93：交互の気筒があるのに始まった");
    // 1 気筒だけ遅れて収束する：遅い気筒に合わせる
    let late = mk(&|k| [conv(1.2e6, k.saturating_sub(3)), conv(0.95, k.saturating_sub(3))]);
    assert_eq!(steady_start(&[s1.clone(), late.clone(), s1.clone(), s1], EPS_CYC), Some(want + 3), "K-93：遅れて収束する気筒に合わせない");
    // IMEP がほぼ 0（モータリング）：1 気圧で割るので，0 の近くの小さな揺れで始まりを逃さない
    let mot = mk(&|k| [-1.4e4 + if k < 3 { 5e3 } else { 50.0 * (k % 2) as f64 }, conv(1.05, k)]);
    let got = steady_start(&vec![mot; 4], EPS_CYC);
    assert!(got.is_some_and(|k| k >= 3), "K-93：IMEP がほぼ 0 の系列で始まりが定義どおりでない（{got:?}）");
    // 系列が足りない
    assert_eq!(steady_start(&[vec![[1.0, 1.0]]], EPS_CYC), None);
}

/// K-94（判定 B，次数 1．速い試験）：管の長さを 1/4 にしたモータリングで，セルの幅を 20，10，5 mm にしたとき，各気筒の 2 つ目の吸気弁の閉じまでの記録
/// （どの気筒も吸気の行程を丸ごと通った後）の体積効率と IMEP が収束する．合格は，次数が 1 − 0.3 以上か，細かい 2 つの格子の差が ε_cyc 以下（S-13 のテスト 5）．
#[test]
fn k94_e_a01_e_a08_grid_convergence() {
    let vals: Vec<Vec<[f64; 2]>> = std::thread::scope(|sc| {
        let hs: Vec<_> = [0.02, 0.01, 0.005]
            .map(|dx| {
                sc.spawn(move || {
                    let mut e = motoring().scaled(0.25);
                    e.dx = dx;
                    // どの格子でも CFL の条件が刻みを決めるように（格子を半分にすると時間の刻みも半分）
                    e.dtheta_max = 5f64.to_radians();
                    let mut s = e.build().unwrap();
                    while (0..4).any(|n| s.cylinder(n).cycle_series().count() < 2) {
                        s.step(0.05 * CYCLE / OMEGA).unwrap();
                    }
                    (0..4).map(|n| s.cylinder(n).cycle_series().nth(1).map(|r| [r.eta_v_atm, r.imep]).unwrap()).collect::<Vec<_>>()
                })
            })
            .into_iter()
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    for n in 0..4 {
        for (j, name) in [(0, "体積効率"), (1, "IMEP")] {
            let x = [vals[0][n][j], vals[1][n][j], vals[2][n][j]];
            let (d1, d2) = ((x[1] - x[0]).abs(), (x[2] - x[1]).abs());
            let order = (d1 / d2).log2();
            let scale = if j == 0 { x[2].abs() } else { 101_325.0 };
            println!("K-94 気筒 {} {name}：{:?}，差 {:.3e} {:.3e}，次数 {order:.2}", n + 1, x, d1 / scale, d2 / scale);
            assert!(order >= 1.0 - 0.3 || d2 <= EPS_CYC * scale, "K-94 気筒 {} {name}：次数 {order:.2} が 1 − 0.3 より小さく，細かい 2 つの格子の差 {:.2e} が ε_cyc を超える", n + 1, d2 / scale);
        }
    }
}

/// 保存：燃焼のある 4 気筒の系（大気の端を閉じたもの）で，気筒 1 が燃える 100° の間，質量，元素が変わらず，全エネルギーの変化が −W − Q に合う（判定 A）．
#[test]
fn conservation_inline4_firing() {
    let g = RealGas::default();
    let mut e = firing();
    e.closed_ends = true;
    e.theta0 = (-30f64).to_radians() + CYCLE;
    let mut s = e.build().unwrap();
    let a = s.totals();
    let w0: f64 = (0..4).map(|n| s.cylinder(n).work_total()).sum();
    let q0: f64 = (0..4).map(|n| s.cylinder(n).heat_total()).sum();
    s.step(100f64.to_radians() / OMEGA).unwrap();
    let b = s.totals();
    let work: f64 = (0..4).map(|n| s.cylinder(n).work_total()).sum::<f64>() - w0;
    let heat: f64 = (0..4).map(|n| s.cylinder(n).heat_total()).sum::<f64>() - q0;
    let bs = s.cylinder(0).burn_state();
    println!("保存（4 気筒）：仕事 {work:.3} J，壁への熱 {heat:.3} J，気筒 1 の燃焼の段階 {}，2 ゾーン {}", bs.phase, s.cylinder(0).state_now().two);
    assert!(bs.phase >= 2, "気筒 1 が燃えていない");
    let elem = |t: &[f64; 8]| g.elements(&[t[2], 0.0, t[4], t[5] + t[3], t[6], t[7]]).0;
    let n_ops = s.steps() as f64 * 3.0 * 200.0;
    judge_a("保存（4 気筒の質量）", b[0] - a[0], n_ops, a[0]);
    judge_a("保存（4 気筒の全エネルギー ＋ 仕事 ＋ 熱）", b[1] - a[1] + work + heat, n_ops, a[1].abs() * 20.0 + work.abs() * 1e3);
    let (ea, eb) = (elem(&a), elem(&b));
    for i in 0..4 {
        judge_a(&format!("保存（4 気筒の元素 {i}）"), eb[i] - ea[i], n_ops, ea[i].abs().max(1e-300));
    }
}

/// 測ること（S-13 の 1〜3）：既定の寸法の全負荷・3000 rpm（燃焼あり）の周期定常，気筒ごとの指標，セルの幅 20 と 10 mm の差，1 サイクルの時間（予測として記録．判定しない）．
#[test]
#[ignore]
fn measure_inline4_full_load() {
    std::thread::scope(|sc| {
        let hs: Vec<_> = [0.02, 0.01]
            .map(|dx| {
                sc.spawn(move || {
                    let mut e = firing();
                    e.dx = dx;
                    let mut s = e.build().unwrap();
                    let t0 = std::time::Instant::now();
                    let mut st = None;
                    let mut n_cyc = 0;
                    for k in 0..25 {
                        run_cycles(&mut s, 1);
                        n_cyc = k + 1;
                        let x: Vec<Vec<[f64; 2]>> = (0..4).map(|n| s.cylinder(n).cycle_series().map(|r| [r.imep, r.eta_v_atm]).collect()).collect();
                        st = steady_start(&x, EPS_CYC);
                        if st.is_some() {
                            break;
                        }
                    }
                    let mut out = format!("セルの幅 {} mm：{n_cyc} サイクル {:.1} s（1 サイクル {:.1} s），周期定常の始まり {st:?}\n", dx * 1e3, t0.elapsed().as_secs_f64(), t0.elapsed().as_secs_f64() / n_cyc as f64);
                    for n in 0..4 {
                        let r = s.cylinder(n).last_cycle().unwrap();
                        out += &format!("  気筒 {}：体積効率 {:.4}（大気），{:.4}（サージタンク），IMEP {:.4} MPa，x_b,IVC {:.4}，最高圧力 {:.3} MPa\n", n + 1, r.eta_v_atm, r.eta_v_tank, r.imep / 1e6, r.xb_ivc, r.p_max / 1e6);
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


/// 測ること：燃焼のある 4 気筒の 22 サイクルの，気筒の間の差の推移（出来事の角度でステップを切った効果を見る）．
#[test]
#[ignore]
fn measure_inline4_symmetry_history() {
    let mut s = firing().build().unwrap();
    for k in 0..22 {
        run_cycles(&mut s, 1);
        let r: Vec<_> = (0..4).map(|n| s.cylinder(n).last_cycle().unwrap()).collect();
        let pm: Vec<f64> = r.iter().map(|x| x.p_max).collect();
        let sp = |v: &Vec<f64>| (v.iter().cloned().fold(f64::MIN, f64::max) - v.iter().cloned().fold(f64::MAX, f64::min)) / v[0];
        let im: Vec<f64> = r.iter().map(|x| x.imep).collect();
        let th: Vec<f64> = r.iter().map(|x| x.theta_s.rem_euclid(CYCLE).to_degrees()).collect();
        println!("サイクル {k}：最高圧力 {:?}，差 {:.2e}，IMEP の差 {:.2e}，燃焼の始まり {:?}", pm.iter().map(|x| format!("{:.4}", x / 1e6)).collect::<Vec<_>>(), sp(&pm), sp(&im), th.iter().map(|x| format!("{x:.2}")).collect::<Vec<_>>());
    }
}

/// 測ること：4 気筒のモータリング 2 サイクルの時間と，排気の合流部の解き方の反復の回数．
#[test]
#[ignore]
fn measure_junction_stats() {
    let mut s = motoring().build().unwrap();
    let t0 = std::time::Instant::now();
    run_cycles(&mut s, 2);
    let st = s.junction_state(0).2;
    println!("2 サイクル {:.2} s，解いた {}，外側の平均 {:.2}，内側の平均 {:.2}", t0.elapsed().as_secs_f64(), st.solves, st.outer as f64 / st.solves as f64, st.inner as f64 / st.solves as f64);
}

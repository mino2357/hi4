//! 段階 8a のテスト（S-31：標準の 4 気筒の設定）．新しい式は無いので，保存の検査と，組み立ての検査だけ．

mod common;
use common::*;
use hi4_core::thermo::RealGas;
use hi4_core::turbo::Shaft;
use hi4_core::{Catalyst, Egr, Inline4, System};
use std::f64::consts::PI;

/// 標準の設定（NA か過給．触媒を入れるか）．
fn standard(turbo: bool, catalyst: bool) -> Inline4 {
    let mut e = if turbo { Inline4::standard_turbo() } else { Inline4::standard_na() };
    if !catalyst {
        e.catalyst = None;
    }
    e
}

/// 保存（判定 A．S-31 のテストの 1）：標準の設定（NA，過給．触媒の有無）の大気の端を閉じ，気筒 1 が燃える 100° の間で，質量と元素が変わらず，
/// 気体の全エネルギーの変化が，筒内の仕事，筒内の壁と管の壁（担体を含む）への熱，過給機の軸の分に合う．
#[test]
fn conservation_standard_settings() {
    let g = RealGas::default();
    for (turbo, cat) in [(false, true), (false, false), (true, true), (true, false)] {
        let mut e = standard(turbo, cat);
        e.closed_ends = true;
        e.theta0 = (-30f64).to_radians() + 4.0 * PI;
        let mut s = e.build().unwrap();
        let a = s.totals();
        let w0: f64 = (0..4).map(|n| s.cylinder(n).work_total()).sum();
        let q0: f64 = (0..4).map(|n| s.cylinder(n).heat_total()).sum();
        s.step(100f64.to_radians() / (3000.0 * PI / 30.0)).unwrap();
        let b = s.totals();
        let work: f64 = (0..4).map(|n| s.cylinder(n).work_total()).sum::<f64>() - w0;
        let heat: f64 = (0..4).map(|n| s.cylinder(n).heat_total()).sum::<f64>() - q0;
        // 壁から気体へ入った熱（管．担体を含む）
        let q_pipe: f64 = (0..s.n_pipes()).map(|i| s.pipe(i).wall_heat_total()).sum();
        let (ws, wt) = if turbo { (s.shaft_work(), s.turbine_work()) } else { (0.0, 0.0) };
        let name = format!("標準の設定（過給 {turbo}，触媒 {cat}）");
        println!("{name}：管 {} 本，仕事 {work:.3} J，筒内の壁 {heat:.3} J，管の壁から {q_pipe:.3} J，軸 {ws:.4} J", s.n_pipes());
        let n_ops = s.steps() as f64 * 3.0 * 200.0;
        judge_a(&format!("保存（{name}の質量）"), b[0] - a[0], n_ops, a[0]);
        judge_a(&format!("保存（{name}のエネルギー）"), (b[1] - a[1]) + ws + work + heat - q_pipe + (1.0 - Shaft::ETA_M) * wt, n_ops, a[1].abs() + work.abs() + heat.abs() + q_pipe.abs());
        let elem = |t: &[f64; 8]| g.elements(&[t[2], 0.0, t[4], t[5] + t[3], t[6], t[7]]).0;
        let (ea, eb) = (elem(&a), elem(&b));
        for k in 0..4 {
            judge_a(&format!("保存（{name}の元素 {k}）"), eb[k] - ea[k], n_ops, ea.iter().cloned().fold(0.0, f64::max));
        }
    }
}

/// K-14 の組（E-B01．S-22 の手順 2）：過給圧は，スロットルの前の容積（インタークーラの出口）の圧力の 1 サイクルの平均．
/// 標準の過給の系でスロットルを絞ると（開口の比 0.05），サージタンクの圧力はスロットルの前より大きく下がる．記録した過給圧は，スロットルの前の容積の圧力の平均に合い，サージタンクの平均とは離れている．
#[test]
fn k14_e_b01_boost_measured_before_throttle() {
    let mut e = standard(true, false);
    e.intake_psi = 0.05;
    let mut s = e.build().unwrap();
    let period = 4.0 * PI / (3000.0 * PI / 30.0);
    let n = 720;
    let (mut p_before, mut p_tank) = (0.0, 0.0);
    for _ in 0..n {
        s.step(period / n as f64).unwrap();
        p_before += s.volume_state(5).p / n as f64;
        p_tank += s.volume_state(0).p / n as f64;
    }
    if s.boost_series().count() < 1 {
        s.step_once(f64::INFINITY).unwrap();
    }
    let pb = s.boost_series().next().unwrap().p_boost;
    println!("K-14（E-B01）：記録した過給圧 {:.3} kPa，スロットルの前の容積の平均 {:.3} kPa，サージタンクの平均 {:.3} kPa", pb / 1e3, p_before / 1e3, p_tank / 1e3);
    assert!(p_before - p_tank > 5e3, "スロットルが絞れていない（前後の差 {:.2} kPa）", (p_before - p_tank) / 1e3);
    assert!((pb - p_before).abs() < 0.2 * (p_before - p_tank) && (pb - p_before).abs() < 0.01 * p_before, "K-14（E-B01）：記録した過給圧が，スロットルの前の容積の圧力の平均に合わない");
}

/// 触媒の担体の組み込み（S-31 のテストの 2，手順 5）：担体を入れると，管が 2 本（担体，残り），容積が 2 つ増える．担体を置いた管と残りの管の長さの和に担体の長さを足すと，もとの管の長さ．
/// 担体のセルは 5 個で，セルの幅の最小は，担体の無い系と同じ（全体の刻みを縮めない．利用者の指摘）．
#[test]
fn conservation_catalyst_layout() {
    for (turbo, idx) in [(false, 9usize), (true, 10)] {
        let (with, plain) = (standard(turbo, true).parts().unwrap(), standard(turbo, false).parts().unwrap());
        assert_eq!((with.pipes.len(), with.volumes.len()), (plain.pipes.len() + 2, plain.volumes.len() + 2));
        let len = |c: &hi4_core::PipeConfig| c.dx.iter().sum::<f64>();
        let n = with.pipes.len();
        let (mono, rest) = (&with.pipes[n - 2].0, &with.pipes[n - 1].0);
        assert!(mono.monolith && mono.mono_mass.is_some() && mono.dx.len() == 5, "担体の管になっていない");
        let total = len(&with.pipes[idx].0) + len(mono) + len(rest);
        assert!((total - len(&plain.pipes[idx].0)).abs() <= 1e-12, "管の長さの和が変わった：{total}");
        let min_dx = |p: &hi4_core::SystemParts| p.pipes.iter().flat_map(|(c, _)| c.dx.iter().copied()).fold(f64::INFINITY, f64::min);
        assert!(min_dx(&with) >= min_dx(&plain) - 1e-15, "担体でセルの幅の最小が縮んだ：{} < {}", min_dx(&with), min_dx(&plain));
        // 残りの管は，もとの管の壁の設定（摩擦と壁の熱）を引き継ぐ．大気の端は残りの管の右
        assert_eq!((rest.friction, rest.heat), (plain.pipes[idx].0.friction, plain.pipes[idx].0.heat));
        assert_eq!(standard(turbo, true).sound_ends().unwrap()[0], (n - 1, false));
        assert!(matches!(with.links[n - 1][1], hi4_core::Link::Fixed(_)) && matches!(with.links[idx][1], hi4_core::Link::Volume { .. }));
    }
}

/// 設定の誤り（S-31 のテストの 5）．
#[test]
fn conservation_standard_config_errors() {
    let ok = |f: &dyn Fn(&mut Inline4)| {
        let mut e = Inline4::standard_na();
        f(&mut e);
        e.parts().and_then(System::build).is_ok()
    };
    assert!(ok(&|_| {}));
    assert!(!ok(&|e| e.catalyst = Some(Catalyst::at(0.95))), "担体が管の長さを超える");
    assert!(!ok(&|e| e.catalyst = Some(Catalyst { cells: 2, ..Catalyst::at(0.5) })));
    assert!(!ok(&|e| e.catalyst = Some(Catalyst { t0: 0.0, ..Catalyst::at(0.5) })));
    assert!(!ok(&|e| e.exhaust_wall = Some(-1.0)));
    assert!(!ok(&|e| e.egr = Some(Egr::default())), "触媒と EGR の組み合わせ");
    let mut t = Inline4::standard_turbo();
    t.catalyst = Some(Catalyst::at(0.95));
    assert!(t.parts().is_err());
}

/// 重い条件（`npm run verify:long`）：標準の設定（NA と過給）を 2 サイクル回して，損失の内訳の保存の誤差が小さい（周期定常ではないので，たまった分を除いて見る）．
#[test]
fn long_conservation_standard_two_cycles() {
    for turbo in [false, true] {
        let mut e = standard(turbo, true);
        e.losses = true;
        let mut s = e.build().unwrap();
        let period = 4.0 * PI / (3000.0 * PI / 30.0);
        s.step(2.0 * period).unwrap();
        let r = *s.loss_series().last().unwrap();
        // 周期定常ではないので，ε_res にはたまった分が入る．たまった分と，仕事の食い違い（W_i − W_b − W_f）を除いた残りが保存の誤差（S-29 の保存の検査と同じ式）
        let rest = r.eps_res - r.de_stored - (r.w_ind - r.w_brake - r.w_fric);
        println!("long 標準の設定（過給 {turbo}）：E_f {:.1} J，ε_res {:+.3} J，たまった分 {:+.3} J，残り {rest:+.3e} J", r.e_fuel, r.eps_res, r.de_stored);
        assert!(r.e_fuel > 0.0 && rest.abs() <= 1e-9 * r.e_fuel, "標準の設定の保存の誤差が大きい：{rest:e} J");
    }
}

/// K-11 の標準の設定の分（S-22 の手順 4 の 1．インタークーラの壁温を使う簡易計算）：標準の過給の系を作った直後の過給機の回転とウェイストゲートの面積が，簡易計算の解とちょうど同じ．
#[test]
fn k11_e_m01_e_m03_standard_initial_from_simple() {
    let e = Inline4::standard_turbo();
    let r = e.simple_match().unwrap();
    let s = e.build().unwrap();
    println!("K-11（標準の設定）：簡易計算 ω {:.1} 千 rpm，A_wg {:.4e} m²，過給圧 {:.1} kPa（届く {}）", r.omega * 30.0 / PI / 1e3, r.a_wg, r.p_boost / 1e3, r.reachable);
    assert!(r.solved);
    assert_eq!(s.shaft_state(0).0, r.omega, "K-11：ω_tc の初めの値が簡易計算の解でない");
    assert_eq!(s.valve_area(0), r.a_wg, "K-11：A_wg の初めの値が簡易計算の解でない");
}

/// 測ること（S-31 の 4．手で走らせる）：標準の過給の系で，スロットルを急に閉じたとき（2 サイクル回した後，50 ms で開口の比 1 → 0.05）．CFL 数 0.5 と 0.8 で，
/// 計算が止まらず，状態が有限で正であることと，スロットルの前の圧力の最大を比べる．
#[test]
#[ignore]
fn measure_cfl_throttle_closing() {
    for cfl in [0.5, 0.8] {
        let mut e = Inline4::standard_turbo();
        e.cfl = cfl;
        let period = 4.0 * PI / (3000.0 * PI / 30.0);
        e.throttle_move = Some((0.05, 2.0 * period, 0.05));
        let mut s = e.build().unwrap();
        let (mut pmax, mut pmin) = (0.0f64, f64::INFINITY);
        for _ in 0..(5 * 720) {
            s.step(period / 720.0).unwrap();
            for i in 0..6 {
                let v = s.volume_state(i);
                assert!(v.p > 0.0 && v.t > 0.0 && v.p.is_finite() && v.t.is_finite(), "容積 {i} の状態が有限で正でない（CFL 数 {cfl}）");
            }
            // スロットルの前（インタークーラの出口のタンク．容積 5）と，サージタンク（容積 0）
            pmax = pmax.max(s.volume_state(5).p);
            pmin = pmin.min(s.volume_state(0).p);
        }
        println!("CFL 数 {cfl}：5 サイクル，{} ステップ，スロットルの前の圧力の最大 {:.2} kPa，サージタンクの圧力の最小 {:.2} kPa，過給機 {:.2} 千 rpm", s.steps(), pmax / 1e3, pmin / 1e3, s.shaft_state(0).0 * 30.0 / PI / 1e3);
    }
}

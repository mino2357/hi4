//! 標準の設定（S-31）を何サイクルも回して，サイクルごとの指標を出す（リリースの作成で回す．周期定常の指標の確認と，収束までのサイクルの数）．
//! 使い方：steady [na|turbo] [回転数 3000] [サイクル 40] [開口の比 1] [出す間隔 10]
use hi4_core::Inline4;
use std::f64::consts::PI;
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let turbo = a.get(1).is_some_and(|s| s == "turbo");
    let rpm: f64 = a.get(2).and_then(|s| s.parse().ok()).unwrap_or(3000.0);
    let cycles: usize = a.get(3).and_then(|s| s.parse().ok()).unwrap_or(40);
    let psi: f64 = a.get(4).and_then(|s| s.parse().ok()).unwrap_or(1.0);
    let every: usize = a.get(5).and_then(|s| s.parse().ok()).unwrap_or(10);
    let mut e = if turbo { Inline4::standard_turbo() } else { Inline4::standard_na() };
    e.rpm = rpm;
    e.intake_psi = psi;
    e.losses = true;
    let vd = PI * e.cylinder.geom.bore.powi(2) * e.cylinder.geom.stroke;
    // 試作：環境変数 HI4_CFL で，全部の管の CFL 数を変える（既定は 0.5）
    let mut parts = e.parts().expect("標準の設定");
    if let Some(c) = std::env::var("HI4_CFL").ok().and_then(|v| v.parse::<f64>().ok()) {
        for (cfg, _) in parts.pipes.iter_mut() {
            cfg.cfl = c;
        }
    }
    let mut s = hi4_core::System::build(parts).expect("標準の設定");
    // 試作：環境変数 HI4_THREADS で，管を並べて進めるスレッドの数
    if let Some(n) = std::env::var("HI4_THREADS").ok().and_then(|v| v.parse().ok()) {
        s.set_threads(n);
    }
    let period = 4.0 * PI / (rpm * PI / 30.0);
    let t0 = Instant::now();
    println!("cycle,p_surge_kPa,a_wg_ratio,n_tc_krpm,ign_deg,theta50_deg,ik_max,bmep_MPa,e_fuel_J");
    for k in 1..=cycles {
        s.step(period).expect("計算");
        if k % every != 0 && k != cycles {
            continue;
        }
        let r = *s.loss_series().last().expect("損失の内訳");
        let recs: Vec<_> = (0..4).map(|i| *s.cylinder(i).cycle_series().last().expect("サイクルの記録")).collect();
        let mean = |f: &dyn Fn(&hi4_core::CycleRecord) -> f64| recs.iter().map(f).sum::<f64>() / 4.0;
        let b = s.boost_series().last().copied();
        let a_max = s.boost_control().map(|c| c.a_max).unwrap_or(1.0);
        println!(
            "{k},{:.3},{:.4},{:.3},{:.3},{:.3},{:.4},{:.5},{:.2}",
            b.map_or(s.volume_state(0).p, |b| b.p_boost) / 1e3,
            b.map_or(f64::NAN, |b| b.a_wg / a_max),
            b.map_or(f64::NAN, |b| b.omega * 30.0 / PI / 1e3),
            mean(&|x| x.theta_ign).to_degrees(),
            mean(&|x| x.theta_50.unwrap_or(f64::NAN)).to_degrees(),
            recs.iter().map(|x| x.ik_e).fold(0.0, f64::max),
            r.w_brake / vd / 1e6,
            r.e_fuel
        );
    }
    eprintln!("ステップ {}，", s.steps());
    eprintln!("{cycles} サイクル：{:.1} s（1 サイクル {:.2} s）", t0.elapsed().as_secs_f64(), t0.elapsed().as_secs_f64() / cycles as f64);
}

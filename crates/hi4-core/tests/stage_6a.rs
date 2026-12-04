//! 段階 6a の物理テスト（S-27：触媒の担体の暖機と熱容量）．関数の名前は確かめることの番号（K-nn）で始める．

mod common;
use common::*;
use hi4_core::pipe::SSP_RK3;
use hi4_core::thermo::{RealGas, Warm};
use hi4_core::wall::{self, Friction};
use hi4_core::{EndConfig, Heat, MonoMass, Pipe, PipeConfig, Prim, WallMass, NY};
use std::f64::consts::PI;

const P_ATM: f64 = 101_325.0;
/// 既定の担体（S-27 の手順 7）：前面の径 105 mm，長さ 0.1 m，開口率 0.76，水力直径 1.1 mm．
const D_FRONT: f64 = 0.105;
const LEN: f64 = 0.1;
const D_H: f64 = 1.1e-3;
/// 担体のかさ密度 [kg/m³]（材料の密度 × (1 − 開口率)）．テストの側の基準はこの値から独立に作る（開口率を 2 回掛けていないかも見る．利用者の指摘）
const BULK: f64 = 420.0;
/// K-121 の担体の熱容量の倍率の逆数（速く進めるため）
const SCALE: f64 = 50.0;

fn a_front() -> f64 {
    0.25 * PI * D_FRONT * D_FRONT
}

/// 担体の管（比熱が一定の気体，熱伝達の倍率 `kh`，初めの担体の温度 `tw0`）．`scale` は担体の熱容量の倍率．
fn mono_pipe(n: usize, kh: f64, tw0: f64, scale: f64, k_s: f64, h_e: f64) -> PipeConfig {
    let mm = MonoMass::new(a_front());
    let mut c = PipeConfig::monolith(air(), n, LEN, a_front(), mm.ofa, D_H);
    c.heat = Some(Heat { kh, tw: tw0 });
    c.mono_mass = Some(MonoMass { rho_s: mm.rho_s * scale, k_s, h_e, ..mm });
    c
}

/// K-120（判定 B）：担体の 1 セルの右辺の関数（E-U02）で，気体の状態を一定（600 K，100 kPa，1 m/s）に保ち，軸方向の熱と外への放熱を 0 にして，
/// 300 K から SSP-RK3 で進めた担体の温度が $T + (T_0 - T)\exp(-t\,h_c A_i/C_{mono})$ に，刻みの列（時定数の 1/10，1/20，1/40）で次数 3 で収束する．
#[test]
fn k120_e_u02_substrate_time_constant() {
    let gas = air();
    let (t_gas, t0) = (600.0, 300.0);
    let rho = 100e3 / (gas.r * t_gas);
    let h_c = wall::heat_coeff(&gas, Some(&Friction { kf: 1.0, f_re: 14.2 }), &Heat { kh: 1.0, tw: 0.0 }, rho, 1.0, D_H);
    let dx = LEN / 10.0;
    let mm = MonoMass::new(a_front());
    let c = BULK * mm.c_s * a_front() * dx;
    let a_i = 4.0 * mm.ofa * a_front() * dx / D_H;
    let tau = c / (h_c * a_i);
    let rate = |tw: f64| wall::mono_rate(c, wall::heat_flux(h_c, tw, t_gas) * a_i, 0.0, 0.0, 1.0, 300.0, tw);
    let e = [10usize, 20, 40].map(|m| {
        let dt = tau / m as f64;
        let mut tw = t0;
        for _ in 0..m {
            let s0 = tw;
            for &(a, b, _) in &SSP_RK3 {
                tw = a * s0 + b * (tw + dt * rate(tw));
            }
        }
        let exact = t_gas + (t0 - t_gas) * (-1.0f64).exp();
        println!("K-120：刻み τ/{m}：担体の温度 {tw:.9} K（式 {exact:.9} K），時定数 {tau:.4} s");
        (tw - exact).abs() / (t_gas - t0)
    });
    judge_b("K-120 担体の時定数", e, 3.0, 1e-13);
}

/// K-121 の 1 本：冷えた担体（300 K．熱容量は既定の 1/50．熱伝達の倍率 `kh`．軸方向の熱と外への放熱は 0）に，600 K の気体を流す．
/// 前線（担体の温度 450 K）が長さの 0.3 から 0.7 を進む間の平均の速さと，基準 $\dot m_{in} c_p/(C' + \rho_h c_p \varepsilon_{OFA} A_{front})$ を返す
/// （前後の釣り合いから：$\dot m_{in}$ は入口の流量，$\rho_h$ は高温の側（入口のセル）の気体の密度．定圧では気体の内部エネルギー $\rho c_v T$ が前線の前後で同じ）．
fn front_speed(n: usize, kh: f64) -> (f64, f64) {
    front_speed_dp(n, kh, 150.0)
}

fn front_speed_dp(n: usize, kh: f64, dp: f64) -> (f64, f64) {
    let g = air();
    let mut cfg = mono_pipe(n, kh, 300.0, 1.0 / SCALE, 0.0, 0.0);
    cfg.left = EndConfig { psi: 1.0, p0: P_ATM + dp, t0: 600.0, y0: y_air() };
    cfg.right = EndConfig { psi: 1.0, p0: P_ATM, t0: 300.0, y0: y_air() };
    let init = vec![Prim { rho: P_ATM / (g.r * 300.0), u: 0.0, p: P_ATM, y: y_air() }; n];
    let mut p = Pipe::new(cfg, &init).unwrap();
    let dx = LEN / n as f64;
    // 前線の位置：担体の温度が 450 K を横切る所（セルの中心の間を線形に補う）．無ければ None
    let front = |p: &Pipe| -> Option<f64> {
        let tw: Vec<f64> = (0..n).map(|i| p.wall_temperature(i)).collect();
        (0..n - 1).find(|&i| tw[i] >= 450.0 && tw[i + 1] < 450.0).map(|i| (i as f64 + 0.5 + (tw[i] - 450.0) / (tw[i] - tw[i + 1])) * dx)
    };
    let (x1, x2) = (0.3 * LEN, 0.7 * LEN);
    let (mut t1, mut m1) = (None, 0.0);

    let mut rho_h = vec![];
    let mut prev = (0.0, front(&p).unwrap_or(0.0));
    loop {
        p.step_once(f64::INFINITY).unwrap();
        let Some(x) = front(&p) else { continue };
        let t = p.time();
        // 横切った時刻を，前のステップとの間で線形に補う
        let cross = |xc: f64| prev.0 + (t - prev.0) * (xc - prev.1) / (x - prev.1);
        if t1.is_none() && x >= x1 {
            t1 = Some(cross(x1));
            m1 = p.end_inflow(true)[0];

        }
        if t1.is_some() {
            // 高温の側の気体の密度：入口のセル
            rho_h.push(p.prim(0).rho);
        }
        if x >= x2 {
            let (ta, tb) = (t1.unwrap(), cross(x2));
            let mdot = (p.end_inflow(true)[0] - m1) / (t - ta);
            let rho = rho_h.iter().sum::<f64>() / rho_h.len() as f64;
            let mm = MonoMass::new(a_front());
            let c_len = BULK / SCALE * mm.c_s * a_front();
            let v_ref = mdot * g.cp() / (c_len + rho * g.cp() * mm.ofa * a_front());
            let v = (x2 - x1) / (tb - ta);
            println!("K-121 k_h {kh}，{n} セル：前線の速さ {v:.6e} m/s，基準 {v_ref:.6e} m/s，流量 {:.4} g/s，σ {:.4}，{:.3} s で 0.3 → 0.7", mdot * 1e3, rho * g.cp() * mm.ofa * a_front() / c_len, tb - ta);
            return (v, v_ref);
        }
        prev = (t, x);
        assert!(t < 5.0, "前線が進まない");
    }
}

/// K-121 の判定：熱伝達の倍率 `kh` と差圧 `dp` で，担体と気体をほぼ局所の熱平衡にし，格子の列 `grids` で前線の速さの差が次数 1 以上で 0 へ．
/// `record` なら，既定の熱伝達（$k_h$ = 1，差圧 150 Pa，40 セル）の差も記録する（熱の非平衡で前線が広がり，中間の温度の点が平衡の速さより約 1 % 速く進む．格子によらない）．
fn k121_judge(name: &str, grids: [usize; 3], kh: f64, dp: f64, record: bool) {
    let (r, r1): (Vec<_>, _) = std::thread::scope(|sc| {
        let h: Vec<_> = grids.map(|n| sc.spawn(move || front_speed_dp(n, kh, dp))).into_iter().collect();
        let h1 = record.then(|| sc.spawn(|| front_speed(40, 1.0)));
        (h.into_iter().map(|h| h.join().unwrap()).collect(), h1.map(|h| h.join().unwrap()))
    });
    if let Some(r1) = r1 {
        println!("{name} k_h 1（記録）：中間の温度の点の速さ / 平衡の速さ − 1 = {:+.3e}", r1.0 / r1.1 - 1.0);
    }
    let e = [0, 1, 2].map(|k| (r[k].0 - r[k].1).abs() / r[k].1);
    judge_b(&format!("{name} 前線の速さ（k_h {kh}，差圧 {dp} Pa）"), e, 1.0, 1e-6);
}

/// K-121（判定 B）：温度の前線の進む速さが，気体と担体の熱容量の比から決まる値に収束する．
/// 普段の verify は速い条件：差圧 600 Pa（流量 4 倍．前線が 4 倍速く進む），熱伝達の倍率 64（熱交換の長さを $k_h$ 16，差圧 150 Pa と同じにする），格子 20，40，80 セル
/// （20 と 40 の間は漸近の手前．判定に使う 40 と 80 の間の次数 1.48）．
#[test]
fn k121_e_u02_e_p03_front_speed() {
    k121_judge("K-121", [20, 40, 80], 64.0, 600.0, false);
}

/// K-121 の重い条件（`npm run verify:long`）：差圧 150 Pa，熱伝達の倍率 16，格子 40，80，160 セル．既定の熱伝達の差も記録する．
#[test]
fn long_k121_e_u02_e_p03_front_speed() {
    k121_judge("long K-121", [40, 80, 160], 16.0, 150.0, true);
}

/// 当量比 1 の既燃ガス．
fn burned(g: &RealGas) -> [f64; NY] {
    let af = g.af_st();
    [0.0, 0.0, af / (1.0 + af), 1.0 / (1.0 + af), 0.0, 0.0]
}

/// 保存（判定 A．S-27 のテストの 3）：閉じた担体の管に高温の既燃ガス（6 成分，1000 K，150 kPa）．担体は既定の値で，左半分 400 K，右半分 300 K．
/// 外への放熱が 0 なら気体と担体の全エネルギーが変わらず，正なら，その変化が外へ出た熱の積算と合う．
#[test]
fn conservation_gas_and_substrate() {
    let g = RealGas::default();
    let n = 20;
    for h_e in [0.0, 50.0] {
        let mut cfg = mono_pipe(n, 1.0, 400.0, 1.0, 1.0, h_e);
        cfg.real = Some(g.clone());
        let y = burned(&g);
        let mut w = Warm::default();
        let (p0, t0) = (150e3, 1000.0);
        let mut rho = p0 / (g.r_air() * t0);
        for _ in 0..50 {
            rho = p0 / (g.props(t0, rho, &y, &mut w).unwrap().r * t0);
        }
        let mut p = Pipe::new(cfg, &vec![Prim { rho, u: 0.0, p: p0, y }; n]).unwrap();
        p.set_wall_temperature(|i| if i < n / 2 { 400.0 } else { 300.0 });
        let total = |p: &Pipe| p.totals()[2] + p.wall_energy().0;
        let (e0, w0) = (total(&p), p.wall_energy().0);
        let mut steps = 0.0;
        while p.time() < 0.05 {
            p.step_once(f64::INFINITY).unwrap();
            steps += 1.0;
        }
        let (wall_e, qout) = p.wall_energy();
        let e1 = total(&p);
        let n_ops = steps * 3.0 * (n as f64 + 12.0);
        let scale = p.totals()[2].abs() + wall_e;
        println!("保存（担体．h_e {h_e}）：担体が得た熱 {:.4e} J，外へ出た熱 {qout:.4e} J，担体の温度（左端，右端）{:.4} K，{:.4} K", wall_e - w0, p.wall_temperature(0), p.wall_temperature(n - 1));
        assert!((wall_e - w0).abs() > 0.0 && (h_e == 0.0 || qout > 0.0));
        judge_a(&format!("保存（気体と担体．h_e {h_e}）"), e1 - e0 + qout, n_ops, scale);
    }
}

/// 軸方向の熱伝導（判定 A．S-27 のテストの 4）：気体との熱をなくした担体（$k_h$ = 0，外への放熱 0）を一様でない温度から進めると，
/// 担体の熱の和がちょうど変わらず，最大と最小の差が単調に減る．
#[test]
fn substrate_axial_conduction() {
    let n = 10;
    let g = air();
    // 軸方向の時定数 C/(2G_s) を短くして速く進める（熱伝導率 2000 W/(m·K) で約 0.04 s）
    let mut p = Pipe::new(mono_pipe(n, 0.0, 300.0, 1.0, 2000.0, 0.0), &vec![Prim { rho: P_ATM / (g.r * 300.0), u: 0.0, p: P_ATM, y: y_air() }; n]).unwrap();
    p.set_wall_temperature(|i| if i < 3 { 700.0 } else { 300.0 });
    let e0 = p.wall_energy().0;
    let spread = |p: &Pipe| {
        let t: Vec<f64> = (0..n).map(|i| p.wall_temperature(i)).collect();
        t.iter().cloned().fold(f64::NEG_INFINITY, f64::max) - t.iter().cloned().fold(f64::INFINITY, f64::min)
    };
    let mut last = spread(&p);
    for _ in 0..20 {
        p.step(0.01).unwrap();
        let s = spread(&p);
        assert!(s < last, "最大と最小の差が減らない（{s} ≥ {last}）");
        last = s;
    }
    let e1 = p.wall_energy().0;
    println!("軸方向の熱伝導：0.2 s で差 {last:.4} K（初め 400 K），担体の熱 {e0:.6e} → {e1:.6e} J");
    judge_a("担体の熱の和（軸方向の熱だけ）", e1 - e0, p.steps() as f64 * 3.0 * n as f64 * 4.0, e0);
}

/// 設定の誤り（S-27 のテストの 5）．
#[test]
fn substrate_config_errors() {
    let g = air();
    let init = vec![Prim { rho: P_ATM / (g.r * 300.0), u: 0.0, p: P_ATM, y: y_air() }; 10];
    let ok = |c: PipeConfig| Pipe::new(c, &init).is_ok();
    assert!(ok(mono_pipe(10, 1.0, 300.0, 1.0, 1.0, 5.0)));
    let base = mono_pipe(10, 1.0, 300.0, 1.0, 1.0, 5.0);
    let mm = base.mono_mass.unwrap();
    let with = |f: &dyn Fn(&mut MonoMass)| {
        let mut c = base.clone();
        let mut m = mm;
        f(&mut m);
        c.mono_mass = Some(m);
        c
    };
    let mut bad = vec![
        with(&|m| m.rho_s = 0.0),
        with(&|m| m.rho_s = f64::NAN),
        with(&|m| m.c_s = -1.0),
        with(&|m| m.k_s = -1.0),
        with(&|m| m.h_e = -1.0),
        with(&|m| m.t_amb = 0.0),
        with(&|m| m.ofa = 1.0),
        with(&|m| m.a_front = 0.0),
        // 熱伝導が強すぎて時定数が刻みの 10 倍より短い
        with(&|m| m.k_s = 1e9),
    ];
    // 担体でない管，壁の熱容量と同時，壁の熱の設定が無い，初めの温度が正でない
    let mut c = PipeConfig::uniform(g, 10, LEN, 0.04);
    c.heat = Some(Heat { kh: 1.0, tw: 300.0 });
    c.mono_mass = Some(mm);
    bad.push(c);
    let mut c = base.clone();
    c.wall_mass = Some(WallMass { thickness: 0.002, rho: 7850.0, c: 500.0, h_e: 0.0, t_amb: 300.0 });
    bad.push(c);
    let mut c = base.clone();
    c.heat = None;
    bad.push(c);
    let mut c = base.clone();
    c.heat = Some(Heat { kh: 1.0, tw: 0.0 });
    bad.push(c);
    for c in bad {
        assert!(!ok(c.clone()), "設定の誤りを通した：{:?}", c.mono_mass);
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

/// 測ること（S-27 の 1．予測として記録．判定しない．手で走らせる）：既定の担体（10 セル）で，入口の気体の温度 600，800，1000 K と質量流量 10，30 g/s の組の暖機．
/// 6 成分の気体（空気の組成．反応なし）．入口の容器の圧力は，流量が目標に合うように 10 ms ごとに積分で直す．60 s まで．
#[test]
#[ignore]
fn measure_warmup() {
    let g = RealGas::default();
    std::thread::scope(|sc| {
        for t_in in [600.0, 800.0, 1000.0] {
            for target in [0.010, 0.030] {
                let g = g.clone();
                sc.spawn(move || {
                    let n = 10;
                    let mut cfg = mono_pipe(n, 1.0, 300.0, 1.0, 1.0, 5.0);
                    cfg.real = Some(g.clone());
                    let mut dp = 1500.0 * target / 0.010;
                    cfg.left = EndConfig { psi: 1.0, p0: P_ATM + dp, t0: t_in, y0: hi4_core::Y_AIR };
                    cfg.right = EndConfig { psi: 1.0, p0: P_ATM, t0: 300.0, y0: hi4_core::Y_AIR };
                    let rho = P_ATM / (g.r_air() * 300.0);
                    let mut p = Pipe::new(cfg, &vec![Prim { rho, u: 0.0, p: P_ATM, y: hi4_core::Y_AIR }; n]).unwrap();
                    let c: Vec<f64> = (0..n).map(|_| 1.0).collect();
                    let mean = |p: &Pipe| (0..n).map(|i| c[i] * p.wall_temperature(i)).sum::<f64>() / c.iter().sum::<f64>();
                    let (mut t_mean, mut t_out) = (None, None);
                    let t0 = std::time::Instant::now();
                    let mut m_last = 0.0;
                    for k in 1..=6000 {
                        p.step(0.01).unwrap();
                        let m = p.end_inflow(true)[0];
                        let mdot = (m - m_last) / 0.01;
                        m_last = m;
                        dp = (dp * (1.0 + 0.5 * (target - mdot) / target)).max(10.0);
                        let right = p.config().right;
                        p.set_input(EndConfig { psi: 1.0, p0: P_ATM + dp, t0: t_in, y0: hi4_core::Y_AIR }, right).unwrap();
                        let t = 0.01 * k as f64;
                        if t_mean.is_none() && mean(&p) >= 523.0 {
                            t_mean = Some(t);
                        }
                        if t_out.is_none() && p.wall_temperature(n - 1) >= 523.0 {
                            t_out = Some(t);
                        }
                        if k % 1000 == 0 {
                            let tw: Vec<String> = (0..n).map(|i| format!("{:.0}", p.wall_temperature(i))).collect();
                            log_line("warmup.txt", &format!("入口 {t_in} K，{:.0} g/s（{:.0} s 経過）：{t:.0} s，流量 {:.2} g/s，差圧 {dp:.0} Pa，担体の温度 [{}] K，外へ出た熱 {:.1} J，523 K に平均 {t_mean:?} s，出口 {t_out:?} s", target * 1e3, t0.elapsed().as_secs_f64(), mdot * 1e3, tw.join(" "), p.wall_energy().1));
                        }
                    }
                });
            }
        }
    });
}

/// 測ること（S-27 の 2，3）：K-121 の系（40 セル）で，前線の厚さ（担体の温度が 10 % から 90 % の間の長さ）を，熱伝達の倍率 0.5，1，2 と軸方向の熱伝導の有無で．
/// 担体の熱容量を入れた管と入れない管の 1 ステップの時間．
#[test]
#[ignore]
fn measure_front_and_speed() {
    let g = air();
    for (kh, k_s) in [(0.5, 0.0), (1.0, 0.0), (2.0, 0.0), (1.0, 1.0), (1.0, 50.0)] {
        let n = 40;
        let mut cfg = mono_pipe(n, kh, 300.0, 1.0 / SCALE, k_s, 0.0);
        cfg.left = EndConfig { psi: 1.0, p0: P_ATM + 150.0, t0: 600.0, y0: y_air() };
        cfg.right = EndConfig { psi: 1.0, p0: P_ATM, t0: 300.0, y0: y_air() };
        let mut p = Pipe::new(cfg, &vec![Prim { rho: P_ATM / (g.r * 300.0), u: 0.0, p: P_ATM, y: y_air() }; n]).unwrap();
        let dx = LEN / n as f64;
        let cross = |p: &Pipe, level: f64| (0..n - 1).find(|&i| p.wall_temperature(i) >= level && p.wall_temperature(i + 1) < level).map(|i| (i as f64 + 0.5 + (p.wall_temperature(i) - level) / (p.wall_temperature(i) - p.wall_temperature(i + 1))) * dx);
        loop {
            p.step_once(f64::INFINITY).unwrap();
            if cross(&p, 450.0).is_some_and(|x| x >= 0.5 * LEN) {
                break;
            }
        }
        let th = cross(&p, 330.0).zip(cross(&p, 570.0)).map(|(a, b)| a - b);
        log_line("front.txt", &format!("k_h {kh}，熱伝導率 {k_s} W/(m·K)：前線が中央のとき（{:.3} s），10〜90 % の厚さ {:?} mm", p.time(), th.map(|x| x * 1e3)));
    }
    for with in [true, false] {
        let mut cfg = mono_pipe(40, 1.0, 300.0, 1.0, 1.0, 5.0);
        if !with {
            cfg.mono_mass = None;
        }
        cfg.left = EndConfig { psi: 1.0, p0: P_ATM + 150.0, t0: 600.0, y0: y_air() };
        cfg.right = EndConfig { psi: 1.0, p0: P_ATM, t0: 300.0, y0: y_air() };
        let mut p = Pipe::new(cfg, &vec![Prim { rho: P_ATM / (g.r * 300.0), u: 0.0, p: P_ATM, y: y_air() }; 40]).unwrap();
        let t0 = std::time::Instant::now();
        for _ in 0..20000 {
            p.step_once(f64::INFINITY).unwrap();
        }
        log_line("front.txt", &format!("担体の熱容量 {with}：1 ステップ {:.3} µs（40 セル）", t0.elapsed().as_secs_f64() / 20000.0 * 1e6));
    }
}


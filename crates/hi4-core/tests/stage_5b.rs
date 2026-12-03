//! 段階 5b の物理テスト（S-21：タービンとウェイストゲート）．関数の名前は確かめることの番号（K-nn）で始める．

mod common;
use common::*;
use hi4_core::thermo::RealGas;
use hi4_core::turbo::{isentropic_drop, turbine_efficiency, turbine_flow, twin_flow, Side};
use hi4_core::{Compressor, CompressorConfig, Gas, System, SystemError, SystemParts, Turbine, TurbineConfig, VolumeConfig, VolumeInit, VolumeValve, Y_AIR};
use std::f64::consts::PI;

const P_ATM: f64 = 101_325.0;
const BIG: f64 = 1e12;

fn rpm(n: f64) -> f64 {
    n * PI / 30.0
}

fn vol(name: &str, v: f64, p: f64, t: f64) -> (VolumeConfig, VolumeInit) {
    (VolumeConfig { name: name.into(), volume: v, wall: None }, VolumeInit { p, t, y: Y_AIR })
}

fn turb(inlet: usize, outlet: usize, omega: f64) -> Turbine {
    Turbine { inlet, inlet2: None, outlet, cfg: TurbineConfig::default(), omega }
}

fn parts(vols: Vec<(VolumeConfig, VolumeInit)>, turbines: Vec<Turbine>, valves: Vec<VolumeValve>, compressors: Vec<Compressor>, real: bool) -> SystemParts {
    SystemParts { volumes: vols, turbines, valves, compressors, real: real.then(RealGas::default), ..Default::default() }
}

fn side(g: &Gas, p: f64, t: f64) -> Side {
    Side { p, t, r: g.r, gamma: g.gamma }
}

/// テストの側で独立に書いた，比熱が一定の気体の仕事率（E-O02，E-T03〜E-T08，E-T10）．中間の圧力は 2 分法．
fn power_ref(g: &Gas, c: &TurbineConfig, omega: f64, p03: f64, t03: f64, p4: f64) -> f64 {
    if p03 <= p4 {
        return 0.0;
    }
    let psi = |r: f64| {
        let k = g.gamma;
        let rc = (2.0 / (k + 1.0)).powf(k / (k - 1.0));
        if r > rc { (2.0 * k / (k - 1.0) * (r.powf(2.0 / k) - r.powf((k + 1.0) / k))).max(0.0).sqrt() } else { k.sqrt() * (2.0 / (k + 1.0)).powf((k + 1.0) / (2.0 * (k - 1.0))) }
    };
    let q = (g.r * t03).sqrt();
    let f = |pm: f64| 2.0 * c.a_n * p03 / q * psi(pm / p03) - c.a_r * pm / q * psi(p4 / pm);
    let (mut lo, mut hi) = (p4, p03);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if f(mid) > 0.0 { lo = mid } else { hi = mid }
    }
    let pm = 0.5 * (lo + hi);
    let m = c.a_r * pm / q * psi(p4 / pm);
    let cp = g.gamma * g.r / (g.gamma - 1.0);
    let dh = cp * t03 * (1.0 - (p4 / p03).powf((g.gamma - 1.0) / g.gamma));
    let nu = 0.5 * c.d_t * omega / (2.0 * dh).sqrt();
    let eta = (c.eta_max * (1.0 - ((nu - c.nu_opt) / c.nu_opt).powi(2))).max(0.0);
    eta * m * dh
}

/// K-06 の系：大きい容積（200 kPa，1000 K）→ 止まったコンプレッサ（気体の柱）→ タービンの入口の容積（1 L）→ タービン（150 000 rpm）→ 出口の大きい容積．
fn k06_system() -> System {
    System::build(parts(
        vec![vol("貯め", BIG, 2.0 * P_ATM, 1000.0), vol("入口", 1e-3, 1.2 * P_ATM, 1000.0), vol("出口", BIG, P_ATM, 800.0)],
        vec![turb(1, 2, rpm(150e3))],
        vec![],
        vec![Compressor { inlet: 0, outlet: 1, cfg: CompressorConfig::default(), omega: 0.0, mdot0: 0.0 }],
        false,
    ))
    .unwrap()
}

/// K-06（判定 B．次数 3）：入口の容積の圧力が振動する系で，段の重みで積んだ ∫P_t dt が，細かい刻みの計算の各ステップの状態をテストの側の式に入れて
/// Simpson の公式で積んだ値に，刻みの列で 3 次で収束する．入口が一定なら，∫P_t dt / t が瞬時の P_t と丸めで合う（判定 A）．
#[test]
fn k06_e_t08_work_integral() {
    let g = Gas::air();
    let c = TurbineConfig::default();
    let t_end = 0.011;
    // 基準：細かい刻み（12 800 ステップ）の状態から Simpson（3200 と 6400 の差は 2e-10．測った）
    let n_f = 12800;
    let mut s = k06_system();
    let st = |s: &System| (s.volume_state(1).p, s.volume_state(1).t, s.volume_state(2).p);
    let mut vals = vec![st(&s)];
    let (mut lo, mut hi) = (f64::INFINITY, 0.0f64);
    for _ in 0..n_f {
        s.step(t_end / n_f as f64).unwrap();
        let x = st(&s);
        lo = lo.min(x.0);
        hi = hi.max(x.0);
        vals.push(x);
    }
    let h = t_end / n_f as f64;
    let pw: Vec<f64> = vals.iter().map(|&(p03, t03, p4)| power_ref(&g, &c, rpm(150e3), p03, t03, p4)).collect();
    let simpson = h / 3.0 * (pw[0] + pw[n_f] + (1..n_f).map(|k| if k % 2 == 1 { 4.0 } else { 2.0 } * pw[k]).sum::<f64>());
    println!("K-06：入口の圧力 {:.1}〜{:.1} kPa，基準の ∫P_t dt {simpson:.6} J（細かい計算の段の重みの積算 {:.6} J）", lo / 1e3, hi / 1e3, s.turbine_work());
    // 刻み 50〜100 は収束の前（誤差の符号が変わる．測った）なので，200，400，800 ステップ（振動の 1 周期あたり 100〜400）で次数を見る
    let errs: [f64; 3] = [200, 400, 800].map(|n| {
        let mut s = k06_system();
        for _ in 0..n {
            s.step(t_end / n as f64).unwrap();
        }
        (s.turbine_work() - simpson).abs() / simpson
    });
    judge_b("K-06 ∫P_t dt", errs, 3.0, 1e-11);
    // 入口が一定
    let mut s = System::build(parts(vec![vol("入口", BIG, 2.0 * P_ATM, 1000.0), vol("出口", BIG, P_ATM, 800.0)], vec![turb(0, 1, rpm(150e3))], vec![], vec![], false)).unwrap();
    for _ in 0..100 {
        s.step(1e-5).unwrap();
    }
    let p = s.turbine_state(0).power;
    println!("K-06 入口が一定：P_t {p:.4} W，∫P_t dt / t {:.4} W（流量 {:.5} kg/s，効率 {:.4}，速度比 {:.4}，p_m {:.1} kPa）", s.turbine_work() / s.time(), s.turbine_state(0).mdot, s.turbine_state(0).eta, s.turbine_state(0).nu, s.turbine_state(0).p_m / 1e3);
    judge_a("K-06 入口が一定の瞬時値と平均", s.turbine_work() / s.time() - p, 400.0, p);
}

/// K-07（判定 A）：ウェイストゲートの面積 0 で流量がちょうど 0（差圧があっても，どちらの向きでも）．系の中では容積の量が丸めの大きさでしか変わらない
/// （流量 0 でも SSP-RK3 の更新 0.75q₀ + 0.25q が最後の桁を変える）．
#[test]
fn k07_e_g01_closed_wastegate() {
    let g = Gas::air();
    for (pa, pb) in [(2.0 * P_ATM, P_ATM), (P_ATM, 3.0 * P_ATM), (P_ATM, P_ATM)] {
        assert_eq!(hi4_core::turbo::valve_flow(0.0, side(&g, pa, 1000.0), side(&g, pb, 800.0)), 0.0, "K-07：面積 0 の弁の流量が 0 でない");
    }
    let mut s = System::build(parts(vec![vol("入口", 1e-3, 2.0 * P_ATM, 1000.0), vol("出口", 1e-3, P_ATM, 800.0)], vec![], vec![VolumeValve { a: 0, b: 1, area: 0.0 }], vec![], false)).unwrap();
    let (a, b) = (s.volume_totals(0), s.volume_totals(1));
    for _ in 0..100 {
        s.step(1e-5).unwrap();
    }
    for (x, y) in [(a, s.volume_totals(0)), (b, s.volume_totals(1))] {
        judge_a("K-07 面積 0 の弁の両側の質量", y[0] - x[0], 100.0 * 3.0 * 4.0, x[0]);
        judge_a("K-07 面積 0 の弁の両側のエネルギー", y[1] - x[1], 100.0 * 3.0 * 4.0, x[1]);
    }
}

/// K-08（判定 A）：膨張比 1 で流量と仕事率がちょうど 0．膨張比 → 1⁺ で，速度比のゼロ除算をせず，効率は 0 以上で有限，仕事率は 0 へ近づく（利用者の指摘）．
#[test]
fn k08_e_t07_e_t08_unit_ratio() {
    let g = Gas::air();
    let c = TurbineConfig::default();
    let mut s = System::build(parts(vec![vol("入口", 1e-3, P_ATM, 1000.0), vol("出口", 1e-3, P_ATM, 800.0)], vec![turb(0, 1, rpm(150e3))], vec![], vec![], false)).unwrap();
    let st = s.turbine_state(0);
    assert_eq!((st.mdot, st.power, st.dh_s, st.eta), (0.0, 0.0, 0.0, 0.0), "K-08：膨張比 1 で流量か仕事率が 0 でない");
    s.step(1e-5).unwrap();
    let mut prev = f64::INFINITY;
    for e in [1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 1e-14, 1e-16] {
        let p03 = P_ATM * (1.0 + e);
        let (m, _) = turbine_flow(&c, side(&g, p03, 1000.0), side(&g, P_ATM, 800.0)).unwrap();
        let dh = isentropic_drop(1000.0, p03, P_ATM, &g, None).unwrap();
        let (nu, eta) = turbine_efficiency(&c, 0.5 * c.d_t * rpm(150e3), dh);
        let p = eta * m * dh;
        println!("K-08 膨張比 1 + {e:e}：流量 {m:.3e}，落差 {dh:.3e}，速度比 {nu:.3e}，効率 {eta:.3e}，仕事率 {p:.3e} W");
        assert!(m.is_finite() && m >= 0.0 && eta.is_finite() && eta >= 0.0 && p.is_finite() && p >= 0.0, "K-08：膨張比 1 の近くで有限でない");
        assert!(p <= prev, "K-08：仕事率が 0 へ近づかない");
        prev = p;
    }
    // 速度比を最適にしたとき（周速を C_s に合わせる）も，仕事率は落差とともに 0 へ近づく（効率は η_max のまま有限）
    let mut prev = f64::INFINITY;
    for e in [1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12] {
        let p03 = P_ATM * (1.0 + e);
        let (m, _) = turbine_flow(&c, side(&g, p03, 1000.0), side(&g, P_ATM, 800.0)).unwrap();
        let dh = isentropic_drop(1000.0, p03, P_ATM, &g, None).unwrap();
        let (nu, eta) = turbine_efficiency(&c, c.nu_opt * (2.0 * dh).sqrt(), dh);
        let p = eta * m * dh;
        println!("K-08 最適の速度比 膨張比 1 + {e:e}：速度比 {nu:.6}，効率 {eta:.6}，仕事率 {p:.3e} W");
        assert!((eta - c.eta_max).abs() < 1e-9 && p < prev && p >= 0.0, "K-08：最適の速度比で仕事率が 0 へ近づかない");
        prev = p;
    }
    // 落差が 0 か負，周速 0 でも有限
    for (u, dh) in [(0.0, 0.0), (300.0, 0.0), (300.0, -1.0), (0.0, 1e5), (300.0, 1e-300)] {
        let (_, eta) = turbine_efficiency(&c, u, dh);
        assert!(eta.is_finite() && eta >= 0.0, "効率が有限で 0 以上でない（U {u}，落差 {dh}）");
    }
}

/// K-09：逆向き（p03 < p4）で，状態が有限，流量が負（出口から入口へ），仕事率が 0．逆流は等エンタルピー（P_t = 0）で，閉じた系のエネルギーが保存する．
#[test]
fn k09_e_t07_e_t08_reverse() {
    for real in [false, true] {
        let mut s = System::build(parts(vec![vol("入口", 1e-3, P_ATM, 600.0), vol("出口", 3e-3, 1.5 * P_ATM, 900.0)], vec![turb(0, 1, rpm(150e3))], vec![], vec![], real)).unwrap();
        let a = s.totals();
        let mut seen = false;
        for _ in 0..2000 {
            s.step(1e-5).unwrap();
            let t = s.turbine_state(0);
            assert!(t.mdot.is_finite() && t.power == 0.0, "K-09：逆向きで仕事率が 0 でないか有限でない");
            seen |= t.mdot < 0.0;
        }
        let b = s.totals();
        println!("K-09（6 成分 {real}）：入口 {:.1} kPa，{:.1} K，出口 {:.1} kPa，仕事の積算 {}", s.volume_state(0).p / 1e3, s.volume_state(0).t, s.volume_state(1).p / 1e3, s.turbine_work());
        assert!(seen, "K-09：逆流していない");
        assert_eq!(s.turbine_work(), 0.0);
        judge_a(&format!("K-09 閉じた系のエネルギー（6 成分 {real}）"), b[1] - a[1], 2000.0 * 3.0 * 50.0, a[1].abs());
        judge_a(&format!("K-09 閉じた系の質量（6 成分 {real}）"), b[0] - a[0], 2000.0 * 3.0 * 50.0, a[0]);
    }
}

/// K-16（判定 A）：twin-scroll の 2 つのスクロールの入口を同じにすると，流量の合計が single-scroll の流量と丸めで合う（順流，逆流，膨張比 1）．
#[test]
fn k16_e_t07_e_t10_twin_equals_single() {
    let g = Gas::air();
    let c = TurbineConfig::default();
    for (p03, t03, p4, t4) in [(2.0 * P_ATM, 1100.0, P_ATM, 800.0), (1.05 * P_ATM, 900.0, P_ATM, 700.0), (0.8 * P_ATM, 600.0, P_ATM, 900.0), (P_ATM, 1000.0, P_ATM, 800.0)] {
        let (ms, pms) = turbine_flow(&c, side(&g, p03, t03), side(&g, p4, t4)).unwrap();
        let t_m = if p03 >= p4 { t03 } else { t4 };
        let (m1, m2, mr, pmt) = twin_flow(&c, side(&g, p03, t03), side(&g, p03, t03), side(&g, p4, t4), t_m).unwrap();
        println!("K-16 p03 {:.1} kPa：single {ms:.10e}（p_m {pms:.6}），twin {:.10e}（翼車 {mr:.10e}，p_m {pmt:.6}）", p03 / 1e3, m1 + m2);
        judge_a(&format!("K-16 p03 {:.1} kPa の流量の合計", p03 / 1e3), (m1 + m2) - ms, 4000.0, ms.abs().max(1e-30));
        judge_a(&format!("K-16 p03 {:.1} kPa の翼車の流量", p03 / 1e3), mr - ms, 4000.0, ms.abs().max(1e-30));
    }
}

/// 保存（判定 A）：閉じた系（入口の容積 → タービン → 出口の容積，ウェイストゲート，6 成分の気体）で，質量と元素が変わらず，全エネルギーの変化が −∫P_t dt に合う．
#[test]
fn conservation_turbine_closed() {
    let g = RealGas::default();
    let mut s = System::build(parts(vec![vol("入口", 2e-3, 2.5 * P_ATM, 1100.0), vol("出口", 3e-3, P_ATM, 800.0)], vec![turb(0, 1, rpm(150e3))], vec![VolumeValve { a: 0, b: 1, area: 2e-5 }], vec![], true)).unwrap();
    let a = s.totals();
    let n = 2000;
    for _ in 0..n {
        s.step(1e-5).unwrap();
    }
    let b = s.totals();
    let w = s.turbine_work();
    println!("保存（タービン）：∫P_t dt {w:.4} J，入口 {:.1} kPa，{:.1} K，出口 {:.1} kPa，{:.1} K", s.volume_state(0).p / 1e3, s.volume_state(0).t, s.volume_state(1).p / 1e3, s.volume_state(1).t);
    assert!(w > 0.0);
    let n_ops = n as f64 * 3.0 * 50.0;
    judge_a("保存（質量）", b[0] - a[0], n_ops, a[0]);
    judge_a("保存（エネルギー + ∫P_t dt）", (b[1] - a[1]) + w, n_ops, a[1].abs() + w);
    let elem = |t: &[f64; 8]| g.elements(&[t[2], t[3], t[4], t[5], t[6], t[7]]).0;
    let (ea, eb) = (elem(&a), elem(&b));
    for k in 0..4 {
        judge_a(&format!("保存（元素 {k}）"), eb[k] - ea[k], n_ops, ea.iter().cloned().fold(0.0, f64::max));
    }
}

/// 低温の高い膨張比（利用者の指摘）：6 成分の気体で，等エントロピーの膨張の温度が熱物性の範囲の下限（200 K）を下回るときは，値を作らずに誤りを返す．
#[test]
fn k09_e_t03_below_t_min_error() {
    let g = RealGas::default();
    let mut w = hi4_core::thermo::Warm::default();
    let rho = 10.0 * P_ATM / (g.r_air() * 300.0);
    let n = g.composition(300.0, rho, &Y_AIR, &mut w).unwrap();
    // 300 K から膨張比 10：比熱が一定なら 155 K
    assert!(isentropic_drop(300.0, 10.0 * P_ATM, P_ATM, &Gas::air(), Some((&g, &n, 0.0))).is_err(), "T4s < 200 K で誤りを返さない");
    assert!(isentropic_drop(300.0, 1.5 * P_ATM, P_ATM, &Gas::air(), Some((&g, &n, 0.0))).is_ok());
    let r = System::build(parts(vec![vol("入口", 1e-3, 10.0 * P_ATM, 300.0), vol("出口", 1e-3, P_ATM, 300.0)], vec![turb(0, 1, rpm(100e3))], vec![], vec![], true));
    assert!(matches!(r, Err(SystemError::Turbine { index: 0, .. })), "系が誤りを返さない：{:?}", r.err());
}

/// 設定の誤り（S-21 のテストの 7）．
#[test]
fn k09_turbine_config_errors() {
    let ok = |t: Turbine| System::build(parts(vec![vol("a", 1e-3, P_ATM, 800.0), vol("b", 1e-3, P_ATM, 800.0)], vec![t], vec![], vec![], false)).is_ok();
    assert!(ok(turb(0, 1, 1000.0)));
    let mut bad = vec![turb(0, 0, 1000.0), turb(0, 7, 1000.0), turb(0, 1, -1.0), turb(0, 1, f64::INFINITY)];
    for f in [|c: &mut TurbineConfig| c.d_t = 0.0, |c: &mut TurbineConfig| c.a_n = -1.0, |c: &mut TurbineConfig| c.a_r = f64::NAN, |c: &mut TurbineConfig| c.eta_max = 0.0, |c: &mut TurbineConfig| c.eta_max = 1.1, |c: &mut TurbineConfig| c.nu_opt = 0.0] {
        let mut t = turb(0, 1, 1000.0);
        f(&mut t.cfg);
        bad.push(t);
    }
    for t in bad {
        assert!(!ok(t), "設定の誤りを通した：{t:?}");
    }
}


/// 測ること（S-21 の 1〜3．予測として記録．判定しない）．
#[test]
#[ignore]
fn measure_turbine() {
    // 1. map：入口と出口を大きい容積にした瞬時の値（比熱が一定と 6 成分）
    for real in [false, true] {
        for t03 in [900.0, 1100.0] {
            for pi in [1.2, 1.5, 2.0, 2.5, 3.0] {
                let mut row = vec![];
                for n in [100e3, 150e3, 200e3] {
                    let s = System::build(parts(vec![vol("入口", BIG, pi * 1.05 * P_ATM, t03), vol("出口", BIG, 1.05 * P_ATM, 800.0)], vec![turb(0, 1, rpm(n))], vec![], vec![], real)).unwrap();
                    let t = s.turbine_state(0);
                    row.push(format!("{:.0}k：ν {:.2} η {:.3} P {:.1} kW", n / 1e3, t.nu, t.eta, t.power / 1e3));
                    if n == 100e3 {
                        row.insert(0, format!("ṁ {:.4} kg/s，p_m/p03 {:.3}，Δh_s {:.1} kJ/kg", t.mdot, t.p_m / (pi * 1.05 * P_ATM), t.dh_s / 1e3));
                    }
                }
                println!("map（6 成分 {real}）T03 {t03} K π {pi}：{}", row.join("；"));
            }
        }
    }
    // 2. 脈動する入口（K-06 の系）の 1 周期の軌跡
    let mut s = k06_system();
    let (mut pmax, mut psum, mut k) = (0.0f64, 0.0, 0);
    let mut traj = vec![];
    for i in 0..1100 {
        s.step(1e-5).unwrap();
        let t = s.turbine_state(0);
        pmax = pmax.max(t.power);
        psum += t.power;
        k += 1;
        if i % 50 == 0 {
            traj.push(format!("({:.3}，{:.4})", t.pi_t, t.mdot));
        }
    }
    println!("脈動する入口：膨張比と流量の軌跡（0.5 ms ごと）{}；仕事率の最大 {:.1} kW，平均 {:.1} kW", traj.join(" "), pmax / 1e3, psum / k as f64 / 1e3);
    // 3. 速さ
    for real in [false, true] {
        let mut s = System::build(parts(vec![vol("入口", 2e-3, 2.5 * P_ATM, 1100.0), vol("出口", BIG, P_ATM, 800.0)], vec![turb(0, 1, rpm(150e3))], vec![VolumeValve { a: 0, b: 1, area: 1e-5 }], vec![], real)).unwrap();
        let t = std::time::Instant::now();
        for _ in 0..20000 {
            s.step(1e-6).unwrap();
        }
        println!("速さ（6 成分 {real}）：1 ステップ {:.2} µs（タービン 1，弁 1，容積 2）", t.elapsed().as_secs_f64() / 20000.0 * 1e6);
    }
}

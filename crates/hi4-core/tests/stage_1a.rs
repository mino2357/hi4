//! 段階 1a の物理テスト（S-01，S-02）．関数の名前は確かめることの番号（K-nn）で始める．
//! 判定は `docs/model/README.md` の A（丸めの上界），B（収束の次数），C（名前を付けた設定）．

mod common;
use common::*;
use hi4_core::end::{self, psi_fn};
use hi4_core::{EndConfig, Error, Friction, Heat, Pipe, PipeConfig, Prim};

const P_ATM: f64 = 101_325.0;
const T_ATM: f64 = 300.0;

fn rho_of(p: f64, t: f64) -> f64 {
    p / (287.0 * t)
}

/// 管の中の L1 の誤差 $\sum \lvert q_i - q(x_i)\rvert\,\Delta x$．
fn l1(p: &Pipe, f: impl Fn(&Prim) -> f64, exact: impl Fn(f64) -> f64) -> f64 {
    (0..p.n()).map(|i| (f(&p.prim(i)) - exact(p.x(i))).abs() * p.config().dx[i]).sum()
}

// ---------------------------------------------------------------- R-01

/// K-20：断面積が 4 倍に変わる管の静止の保持（判定 A）．
#[test]
fn k20_e_p02_static_area_change() {
    let n = 100;
    let mut cfg = closed(n, 1.0);
    let a0 = cfg.area[0];
    for (j, a) in cfg.area.iter_mut().enumerate() {
        let x = j as f64 / n as f64;
        *a = a0 * (1.0 + 3.0 * ((x - 0.4) / 0.2).clamp(0.0, 1.0));
    }
    let mut p = pipe_with(cfg, |_| (rho_of(P_ATM, T_ATM), 0.0, P_ATM, y_air()));
    let steps = 200;
    for _ in 0..steps {
        p.step_once(f64::INFINITY).unwrap();
    }
    let dt = p.last_dt();
    let mut worst = 0.0_f64;
    let mut bound = 0.0_f64;
    for i in 0..n {
        let c = p.config();
        let s = P_ATM * (c.area[i] + c.area[i + 1] + (c.area[i + 1] - c.area[i]).abs()) / p.volume(i) * dt * (3 * steps) as f64;
        let w = p.prim(i);
        if (w.rho * w.u).abs() / s > worst / bound.max(1e-300) {
            worst = (w.rho * w.u).abs();
            bound = s;
        }
    }
    judge_a("K-20 静止の保持（運動量）", worst, 8.0, bound);
}

/// 先細末広の管の亜音速の定常の流れの，面積と Mach 数の関係からのずれ（L1）．
fn nozzle_error(n: usize) -> f64 {
    let l = 1.0;
    let mut cfg = closed(n, l);
    let at = cfg.area[0];
    for (j, a) in cfg.area.iter_mut().enumerate() {
        let x = j as f64 / n as f64;
        *a = at * (1.0 + 1.0 * (x - 0.5).powi(2) * 4.0 * 0.5);
    }
    let p0 = 1.08 * P_ATM;
    cfg.left = vessel(1.0, p0, T_ATM);
    cfg.right = vessel(1.0, P_ATM, T_ATM);
    let mut p = pipe_with(cfg, |_| (rho_of(P_ATM, T_ATM), 0.0, P_ATM, y_air()));
    // 定常に達したら止める（上限は 120 L/a．中央の流量の 5 L/a ごとの相対の変化が 1e-9 以下．いちばん細かい格子の誤差 1.5e-5 より十分小さい）
    let t = run_to_steady(&mut p, 5.0 * l / 347.0, 120.0 * l / 347.0, 1e-9, |p| p.prim(n / 2).rho * p.prim(n / 2).u);
    println!("  K-21 n {n}：{:.0} L/a で定常", t * 347.0 / l);
    let g: f64 = 1.4;
    let c = p.config().clone();
    // 流量は中央のセルの値，よどみの状態は容器
    let mid = p.prim(n / 2);
    let mdot = mid.rho * mid.u * 0.5 * (c.area[n / 2] + c.area[n / 2 + 1]);
    let k = p0 / (287.0 * T_ATM).sqrt() * g.sqrt();
    (0..n)
        .map(|i| {
            let a = 0.5 * (c.area[i] + c.area[i + 1]);
            let target = mdot / (a * k);
            let mut lo = 0.0;
            let mut hi = 1.0;
            for _ in 0..100 {
                let m = 0.5 * (lo + hi);
                let v = m * (1.0 + 0.5 * (g - 1.0) * m * m).powf(-(g + 1.0) / (2.0 * (g - 1.0)));
                if v < target { lo = m } else { hi = m }
            }
            let w = p.prim(i);
            let mach = w.u / (g * w.p / w.rho).sqrt();
            (mach - 0.5 * (lo + hi)).abs() * c.dx[i]
        })
        .sum()
}

/// K-21：先細末広の管の亜音速の定常の流れ（判定 B，次数 2）．
#[test]
fn k21_e_p01_e_p02_e_p03_nozzle() {
    let e = std::thread::scope(|sc| [25, 50, 100].map(|n| sc.spawn(move || nozzle_error(n))).map(|h| h.join().unwrap()));
    judge_b("K-21 先細末広の管", e, 2.0, 1e-10);
}

fn shock_tube(n: usize, y_split: bool) -> Pipe {
    let (pl, tl, pr, tr) = (500e3, 1200.0, 100e3, 400.0);
    pipe_with(closed(n, 1.0), |x| {
        if x < 0.5 {
            (rho_of(pl, tl), 0.0, pl, y_air())
        } else {
            (rho_of(pr, tr), 0.0, pr, if y_split { y_burned_air() } else { y_air() })
        }
    })
}

/// K-22：どのステップでも CFL の条件を守る．
#[test]
fn k22_e_p12_cfl() {
    let mut p = shock_tube(200, false);
    let g = p.config().gas;
    let cfl = p.config().cfl;
    for _ in 0..300 {
        let w: Vec<Prim> = (0..p.n()).map(|i| p.prim(i)).collect();
        let dt = p.step_once(f64::INFINITY).unwrap();
        let worst = (0..p.n()).map(|i| (w[i].u.abs() + g.sound(w[i].rho, w[i].p)) * dt / p.config().dx[i]).fold(0.0, f64::max);
        assert!(worst <= cfl * (1.0 + 1e-12), "K-22：{worst} > {cfl}");
    }
}

/// K-23：同じ設定から始めた 2 回の計算の結果が同じ．
#[test]
fn k23_e_p01_reproducible() {
    let run = || {
        let mut p = shock_tube(200, true);
        p.step(4e-4).unwrap();
        (0..p.n()).map(|i| p.prim(i)).collect::<Vec<_>>()
    };
    let (a, b) = (run(), run());
    for (x, y) in a.iter().zip(&b) {
        for (u, v) in [(x.rho, y.rho), (x.u, y.u), (x.p, y.p)] {
            assert!((u - v).abs() <= 1e-9 * u.abs().max(1.0), "K-23：{u} と {v}");
        }
    }
}

// ---------------------------------------------------------------- R-02

const T_TUBE: f64 = 4e-4;

fn tube_exact() -> Riemann {
    Riemann::new(1.4, (rho_of(500e3, 1200.0), 0.0, 500e3), (rho_of(100e3, 400.0), 0.0, 100e3))
}

/// K-25：排気に近い条件の衝撃波管（判定 B，次数 1．正のまま）．
#[test]
fn k25_e_p11_shock_tube() {
    let ex = tube_exact();
    let mut e = [0.0; 3];
    for (j, n) in [200, 400, 800].into_iter().enumerate() {
        let mut p = shock_tube(n, false);
        p.step(T_TUBE).unwrap();
        e[j] = l1(&p, |w| w.rho, |x| ex.sample((x - 0.5) / T_TUBE).0);
    }
    judge_b("K-25 衝撃波管（密度）", e, 1.0, 1e-12);
}

/// K-26：K-25 で，密度と圧力が初期の範囲からはみ出す大きさ（判定 C：ε_over）．
#[test]
fn k26_e_p10_overshoot() {
    let mut p = shock_tube(400, false);
    p.step(T_TUBE).unwrap();
    let (rmin, rmax) = (rho_of(100e3, 400.0), rho_of(500e3, 1200.0));
    let (rmin, rmax) = (rmin.min(rmax), rmin.max(rmax));
    let mut over = 0.0_f64;
    // 厳密解の範囲（衝撃波の後ろの密度は初めの範囲を超えるので，厳密解の最小と最大で測る）
    let ex = tube_exact();
    let (mut elo, mut ehi) = ([f64::MAX; 2], [f64::MIN; 2]);
    for j in 0..20_000 {
        let w = ex.sample(((j as f64 + 0.5) / 20_000.0 - 0.5) / T_TUBE);
        for (k, v) in [w.0, w.2].into_iter().enumerate() {
            elo[k] = elo[k].min(v);
            ehi[k] = ehi[k].max(v);
        }
    }
    let _ = (rmin, rmax);
    for i in 0..p.n() {
        let w = p.prim(i);
        for (k, v) in [w.rho, w.p].into_iter().enumerate() {
            over = over.max((v - ehi[k]) / (ehi[k] - elo[k])).max((elo[k] - v) / (ehi[k] - elo[k]));
        }
    }
    println!("K-26 はみ出し：{over:.3e}（設定 {EPS_OVER}）");
    assert!(over <= EPS_OVER);
}

fn smooth_wave(eps: f64) -> SimpleWave {
    SimpleWave { g: 1.4, rho0: rho_of(P_ATM, T_ATM), p0: P_ATM, eps, x0: 0.3, w: 0.05 }
}

/// K-27：滑らかな圧力の山（単純波）の L1 誤差（判定 B，次数 2）．
#[test]
fn k27_e_p10_e_p11_smooth_wave() {
    let sw = smooth_wave(0.01);
    let t = 0.2 / sw.a0();
    let mut e = [0.0; 3];
    for (j, n) in [200, 400, 800].into_iter().enumerate() {
        let mut p = pipe_with(closed(n, 1.0), |x| {
            let (r, u, pp) = sw.at0(x);
            (r, u, pp, y_air())
        });
        p.step(t).unwrap();
        e[j] = l1(&p, |w| w.p, |x| sw.at(x, t).2);
    }
    judge_b("K-27 滑らかな単純波（圧力）", e, 2.0, 1e-9);
}

/// 圧力の乱れの重心．
fn centroid(p: &Pipe, p0: f64) -> f64 {
    let (mut s, mut m) = (0.0, 0.0);
    for i in 0..p.n() {
        let d = p.prim(i).p - p0;
        s += d * p.x(i) * p.config().dx[i];
        m += d * p.config().dx[i];
    }
    s / m
}

fn pulse_time_error(t0: f64, n: usize) -> f64 {
    let rho0 = rho_of(P_ATM, t0);
    let sw = SimpleWave { g: 1.4, rho0, p0: P_ATM, eps: 1e-3, x0: 0.3, w: 0.05 };
    let t = 0.4 / sw.a0();
    let mut p = pipe_with(closed(n, 1.0), |x| {
        let (r, u, pp) = sw.at0(x);
        (r, u, pp, y_air())
    });
    p.step(t).unwrap();
    // 厳密な単純波の重心（細かい格子で数値積分）
    let m = 20_000;
    let (mut s, mut w) = (0.0, 0.0);
    for i in 0..m {
        let x = (i as f64 + 0.5) / m as f64;
        let d = sw.at(x, t).2 - P_ATM;
        s += d * x;
        w += d;
    }
    (centroid(&p, P_ATM) - s / w).abs()
}

/// K-28：小振幅のパルスが進む速さ（重心の位置の誤差．判定 B，次数 2）．
#[test]
fn k28_e_p11_e_h06_pulse_speed() {
    let e = [pulse_time_error(T_ATM, 100), pulse_time_error(T_ATM, 200), pulse_time_error(T_ATM, 400)];
    judge_b("K-28 パルスの位置", e, 2.0, 1e-12);
}

/// K-29：急峻化した波の前面の幅が 4 セル以下．
#[test]
fn k29_e_p10_steepening() {
    let sw = SimpleWave { g: 1.4, rho0: rho_of(P_ATM, T_ATM), p0: P_ATM, eps: 0.1, x0: 0.3, w: 0.05 };
    let n = 500;
    let len = 2.5;
    // 初めの最大の $-\partial u/\partial x$
    let h = 1e-6;
    let mut dmax = 0.0_f64;
    for i in 0..5000 {
        let x = i as f64 / 5000.0 * 0.6;
        dmax = dmax.max(-(sw.at0(x + h).1 - sw.at0(x - h).1) / (2.0 * h));
    }
    let tb = 2.0 / (2.4 * dmax);
    let mut p = pipe_with(closed(n, len), |x| {
        let (r, u, pp) = sw.at0(x);
        (r, u, pp, y_air())
    });
    p.step(2.0 * tb).unwrap();
    let ps: Vec<f64> = (0..n).map(|i| p.prim(i).p).collect();
    // 前面：1 セルあたりの圧力の差がいちばん大きい所．その 4 セル後ろの値を衝撃波の後ろの値とする
    let ig = (1..n).max_by(|&a, &b| (ps[a - 1] - ps[a]).total_cmp(&(ps[b - 1] - ps[b]))).unwrap();
    let ph = ps[ig.saturating_sub(5)];
    let d = ph - P_ATM;
    let i90 = (ig.saturating_sub(5)..n).find(|&i| ps[i] < P_ATM + 0.9 * d).unwrap();
    let i10 = (ig.saturating_sub(5)..n).find(|&i| ps[i] < P_ATM + 0.1 * d).unwrap();
    println!("K-29 前面の幅：{} セル", i10 - i90);
    assert!(i10 - i90 <= 4, "K-29：前面の幅 {} セル", i10 - i90);
}

/// K-30：正でない状態になると止まり，場所と時刻を記録し，その後は状態が変わらない．
#[test]
fn k30_e_p01_stop_on_nonphysical() {
    // 壁温 0 K の壁へ，1 ステップで気体の内部エネルギーを超える熱を奪わせる（陽な源の項で温度が負になる）
    let mut cfg = closed(100, 1.0);
    cfg.heat = Some(Heat { kh: 1e9, tw: 0.0 });
    let mut p = pipe_with(cfg, |_| (rho_of(P_ATM, T_ATM), 0.0, P_ATM, y_air()));
    let mut err = None;
    for _ in 0..1000 {
        if let Err(e) = p.step_once(f64::INFINITY) {
            err = Some(e);
            break;
        }
    }
    let e = err.expect("K-30：止まらなかった");
    println!("K-30 止めた：{e:?}");
    assert!(matches!(e, Error::NonPhysical { time, .. } if time == 0.0), "K-30：{e:?}");
    let before: Vec<Prim> = (0..p.n()).map(|i| p.prim(i)).collect();
    assert_eq!(p.step_once(f64::INFINITY), Err(e));
    for (i, w) in before.iter().enumerate() {
        let v = p.prim(i);
        assert!(w.rho == v.rho && w.p == v.p && w.u == v.u);
        assert!(w.rho > 0.0 && w.p > 0.0 && w.p.is_finite());
    }
}

// ---------------------------------------------------------------- R-03（S-02）

/// 右へ進むパルスを右の端で反射させた後の，圧力の乱れの積分の比．
fn reflect_ratio(psi: f64, n: usize, eps: f64) -> f64 {
    let sw = SimpleWave { g: 1.4, rho0: rho_of(P_ATM, T_ATM), p0: P_ATM, eps, x0: 0.5, w: 0.05 };
    let mut cfg = closed(n, 1.0);
    cfg.right = vessel(psi, P_ATM, T_ATM);
    let mut p = pipe_with(cfg, |x| {
        let (r, u, pp) = sw.at0(x);
        (r, u, pp, y_air())
    });
    let integ = |p: &Pipe| (0..p.n()).map(|i| (p.prim(i).p - P_ATM) * p.config().dx[i]).sum::<f64>();
    let i0 = integ(&p);
    p.step(1.0 / sw.a0()).unwrap();
    integ(&p) / i0
}

/// K-31：反射の振幅の比（閉端 +1，大気に開いた端 −1．判定 B，次数 2）．
#[test]
fn k31_e_e02_e_e08_reflection() {
    for (psi, target) in [(0.0, 1.0), (1.0, -1.0)] {
        let e = [100, 200, 400].map(|n| {
            let r1 = reflect_ratio(psi, n, 1e-3);
            if psi == 0.0 {
                return (r1 - target).abs();
            }
            // 大気に開いた端：ずれが振幅に比例するので，振幅 ε，ε/10，ε/100 から振幅 0 へ外挿する
            // （r(ε) = r0 + aε + bε² を 3 点で解く．2 点の 1 次の外挿では ε² の項が 2e-7 残った）
            let (e1, e2, e3) = (1e-3, 1e-4, 1e-5);
            let (r2, r3) = (reflect_ratio(psi, n, e2), reflect_ratio(psi, n, e3));
            let l = |x: f64, a: f64, b: f64| (0.0 - a) * (0.0 - b) / ((x - a) * (x - b));
            let r0 = r1 * l(e1, e2, e3) + r2 * l(e2, e1, e3) + r3 * l(e3, e1, e2);
            (r0 - target).abs()
        });
        judge_b(&format!("K-31 反射（ψ = {psi}）"), e, 2.0, 1e-7);
    }
}

/// 端の圧力の時系列から，最低次の振動の周期を求める（上向きに平均を横切る時刻の間隔）．
fn period(psi_right: f64, n: usize) -> f64 {
    let l = 1.0;
    let mut cfg = closed(n, l);
    cfg.right = vessel(psi_right, P_ATM, T_ATM);
    let mut p = pipe_with(cfg, |x| {
        // 最低次の固有の形：両端が閉じた管は cos(πx/L)，右が開いた管は cos(πx/(2L))
        let k = if psi_right > 0.0 { 0.5 } else { 1.0 };
        let pp = P_ATM * (1.0 + 1e-4 * (k * std::f64::consts::PI * x / l).cos());
        (rho_of(P_ATM, T_ATM) * (pp / P_ATM).powf(1.0 / 1.4), 0.0, pp, y_air())
    });
    let a = (1.4 * 287.0 * T_ATM).sqrt();
    let t_end = 6.0 * 4.0 * l / a;
    let mut last = (0.0, p.prim(0).p - P_ATM);
    let mut cross = vec![];
    while p.time() < t_end {
        p.step_once(f64::INFINITY).unwrap();
        let v = p.prim(0).p - P_ATM;
        if last.1 < 0.0 && v >= 0.0 {
            cross.push(last.0 + (p.time() - last.0) * (-last.1) / (v - last.1));
        }
        last = (p.time(), v);
    }
    (cross[cross.len() - 1] - cross[0]) / (cross.len() - 1) as f64
}

/// K-32：最低次の振動の周期（両端を閉じた管 2L/a，一端を大気に開いた管 4L/a．判定 B，次数 2）．
#[test]
fn k32_e_e08_resonance() {
    let a = (1.4 * 287.0 * T_ATM).sqrt();
    for (psi, target) in [(0.0, 2.0 / a), (1.0, 4.0 / a)] {
        let e = [50, 100, 200].map(|n| (period(psi, n) - target).abs() / target);
        judge_b(&format!("K-32 周期（ψ = {psi}）"), e, 2.0, 1e-9);
    }
}

/// 絞りを通る定常の流れの質量流量の，オリフィスの式からのずれ（相対）．
fn orifice_error(inflow: bool, r: f64, n: usize) -> f64 {
    let psi = 0.2;
    let p0 = 1.2 * P_ATM;
    let mut cfg = closed(n, 0.5);
    if inflow {
        cfg.left = vessel(psi, p0, T_ATM);
        cfg.right = vessel(1.0, r * p0, T_ATM);
    } else {
        cfg.left = vessel(1.0, p0, T_ATM);
        cfg.right = vessel(psi, r * p0, T_ATM);
    }
    let mut p = pipe_with(cfg, |_| (rho_of(P_ATM, T_ATM), 0.0, P_ATM, y_air()));
    // 定常に達したら止める（上限は 240 L/a．流量の 10 L/a ごとの相対の変化が 1e-12 以下）
    let t = run_to_steady(&mut p, 10.0 * 0.5 / 347.0, 240.0 * 0.5 / 347.0, 1e-12, |p| p.prim(n / 2).rho * p.prim(n / 2).u);
    println!("  K-33 流入 {inflow}，圧力比 {r}，n {n}：{:.0} L/a で定常", t * 347.0 / 0.5);
    let a = p.config().area[0];
    let w = p.prim(n / 2);
    let m = w.rho * w.u * a;
    let expect = if inflow {
        let pb = p.boundary(true).p;
        psi * a * p0 / (287.0 * T_ATM).sqrt() * psi_fn(1.4, (pb / p0).min(1.0))
    } else {
        let wb = p.boundary(false);
        let tb = wb.p / (wb.rho * 287.0);
        let ts = tb + wb.u * wb.u / (2.0 * 1004.5);
        let ps = wb.p * (ts / tb).powf(3.5);
        psi * a * ps / (287.0 * ts).sqrt() * psi_fn(1.4, (r * p0 / ps).min(1.0))
    };
    (m - expect).abs() / expect
}

/// K-33：絞りを通る定常の流れの質量流量（流入と流出．圧力比 0.9，0.7，0.3．判定 B）．
/// 定常の流れは格子によらず式と丸めの大きさで合う（25，50，100 セルでも 8，16，32 セルでも誤差 $10^{-12}$ の大きさ）ので，格子は 8，16，32 セルにする（テストの時間を 23 s から 2 s に．2026-12-02）．
#[test]
fn k33_e_e06_e_e07_orifice_flow() {
    // 18 本の計算（6 つの条件 × 3 つの格子）はスレッドで並べて走らせる
    let cases: Vec<(bool, f64)> = [true, false].iter().flat_map(|&i| [0.9, 0.7, 0.3].map(move |r| (i, r))).collect();
    let errs: Vec<[f64; 3]> = std::thread::scope(|sc| {
        let hs: Vec<_> = cases.iter().map(|&(inflow, r)| sc.spawn(move || [8, 16, 32].map(|n| orifice_error(inflow, r, n)))).collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    for (&(inflow, r), e) in cases.iter().zip(errs) {
        judge_b(&format!("K-33 絞り（流入 {inflow}，圧力比 {r}）"), e, 2.0, 1e-9);
    }
}

/// K-34：$\psi = 0$ で $u_b = 0$，$\psi = 1$ の亜音速の流出で $p_b = p_0$（判定 A）．
#[test]
fn k34_e_e06_limits() {
    let g = air();
    for u in [-50.0, 0.0, 80.0] {
        let c = Prim { rho: 1.1, u, p: 1.1e5, y: y_air() };
        let r = end::solve_ideal(&g, &c, &EndConfig::closed(), c.p).unwrap();
        assert_eq!(r.u_b, 0.0, "K-34：閉端で u_b = {}", r.u_b);
        let e = vessel(1.0, 1.0e5, T_ATM);
        let r = end::solve_ideal(&g, &Prim { rho: 1.3, u: 40.0, p: 1.08e5, y: y_air() }, &e, 1.0e5).unwrap();
        if r.u_b > 0.0 && r.u_b < g.sound(r.rho_b, r.p_b) {
            judge_a("K-34 開放端の流出の p_b = p_0", r.p_b - e.p0, 40.0, e.p0);
        }
    }
}

/// K-35：開口の比を時間とともに変え，流れの向きが変わり，チョークする運転で，管端の方程式が求まらなかった回数が 0．
#[test]
fn k35_e_e02_e_e07_robust() {
    let mut cfg = closed(100, 1.0);
    cfg.left = vessel(0.0, 3.0 * P_ATM, 600.0);
    cfg.right = vessel(1.0, P_ATM, T_ATM);
    let mut p = pipe_with(cfg, |_| (rho_of(P_ATM, T_ATM), 0.0, P_ATM, y_air()));
    let period = 0.01;
    while p.time() < 4.0 * period {
        let s = (std::f64::consts::PI * p.time() / period).sin().abs();
        let back = if p.time() < 2.0 * period { 3.0 * P_ATM } else { 0.4 * P_ATM };
        p.set_input(vessel(s, back, 600.0), vessel(1.0 - 0.8 * s, P_ATM, T_ATM)).unwrap();
        p.step_once(f64::INFINITY).expect("K-35：管端の方程式が求まらなかった");
    }
    let st = p.end_stats();
    println!("K-35 管端：解いた回数 {}，反復の平均 {:.2}，最大 {}，度数（0，1〜2，3〜5，6〜10，11〜20，21〜50）{:?}，最大のとき（開口の比，p*/p0，区間の端）{:?}", st.solves, st.iters as f64 / st.solves as f64, st.max_iters, st.hist, st.worst);
}

/// S-02：管端を通るエネルギーが，管の全エネルギーの変化に一致する（判定 A．C-01 の直しの確認）．
#[test]
fn s02_e_e08_end_energy() {
    let mut cfg = closed(100, 1.0);
    cfg.right = vessel(1.0, P_ATM, T_ATM);
    let mut p = pipe_with(cfg, |x| {
        let pp = if x < 0.5 { 1.5 * P_ATM } else { P_ATM };
        (rho_of(pp, 500.0), 0.0, pp, y_air())
    });
    let e0 = p.totals();
    let mut steps = 0.0;
    while p.time() < 0.02 {
        p.step_once(f64::INFINITY).unwrap();
        steps += 1.0;
    }
    let e1 = p.totals();
    let fin = p.inflow();
    for (v, name) in [(0, "質量"), (2, "エネルギー")] {
        judge_a(&format!("S-02 管端の{name}"), e1[v] - e0[v] - fin[v], steps * 3.0 * (p.n() as f64 + 8.0), e0[v].abs() + e1[v].abs() + fin[v].abs());
    }
}

// ---------------------------------------------------------------- R-04，R-05

fn fanno_f(m: f64, g: f64) -> f64 {
    (1.0 - m * m) / (g * m * m) + (g + 1.0) / (2.0 * g) * ((g + 1.0) * m * m / (2.0 + (g - 1.0) * m * m)).ln()
}

fn fanno_error(n: usize) -> f64 {
    let (l, d) = (1.0, 0.02);
    let mut cfg = PipeConfig::uniform(air(), n, l, d);
    cfg.friction = Some(Friction { kf: 1.0, f_re: 16.0 });
    cfg.left = vessel(1.0, 1.25 * P_ATM, T_ATM);
    cfg.right = vessel(1.0, P_ATM, T_ATM);
    let mut p = pipe_with(cfg, |_| (rho_of(P_ATM, T_ATM), 0.0, P_ATM, y_air()));
    // 定常に達したら止める（上限は 60 L/a．流量の 2 L/a ごとの相対の変化が 1e-12 以下）
    run_to_steady(&mut p, 2.0 * l / 347.0, 60.0 * l / 347.0, 1e-12, |p| p.prim(n - 1).rho * p.prim(n - 1).u);
    let g: f64 = 1.4;
    let (w1, w2) = (p.prim(0), p.prim(n - 1));
    let mach = |w: &Prim| w.u / (g * w.p / w.rho).sqrt();
    let (m1, m2) = (mach(&w1), mach(&w2));
    let re = w1.rho * w1.u * d / 1.8e-5;
    let f = 0.0791 * re.powf(-0.25);
    let len = p.x(n - 1) - p.x(0);
    let target = fanno_f(m1, g) - 4.0 * f * len / d;
    let (mut lo, mut hi) = (m1, 1.0);
    for _ in 0..100 {
        let m = 0.5 * (lo + hi);
        if fanno_f(m, g) > target { lo = m } else { hi = m }
    }
    println!("  Fanno n={n}: M1 {m1:.4} M2 {m2:.4} 式 {:.4}", 0.5 * (lo + hi));
    (m2 - 0.5 * (lo + hi)).abs()
}

/// K-36：摩擦のある一定の断面積の管の定常の流れ（Fanno．判定 B，次数 2）．
#[test]
fn k36_e_f03_e_p02_fanno() {
    let e = std::thread::scope(|sc| [25, 50, 100].map(|n| sc.spawn(move || fanno_error(n))).map(|h| h.join().unwrap()));
    judge_b("K-36 Fanno の流れ", e, 2.0, 1e-9);
}

/// K-37：摩擦の力は流れを妨げる向きで，u = 0 で 0．閉じた断熱の管で運動エネルギーが減る．
#[test]
fn k37_e_f03_friction_dissipates() {
    let g = air();
    let fr = Friction { kf: 1.0, f_re: 16.0 };
    for u in [-200.0, -1.0, -1e-6, 0.0, 1e-6, 1.0, 200.0] {
        let tau = hi4_core::wall::shear(&g, &fr, 1.2, u, 0.02);
        assert!(tau * u >= 0.0 && (u != 0.0 || tau == 0.0), "K-37：τ_w = {tau}，u = {u}");
    }
    let mut cfg = PipeConfig::uniform(g, 100, 1.0, 0.01);
    cfg.friction = Some(fr);
    let mut p = pipe_with(cfg, |x| {
        let pp = P_ATM * (1.0 + 0.05 * (-((x - 0.3) / 0.05).powi(2)).exp());
        (rho_of(pp, T_ATM), 0.0, pp, y_air())
    });
    let ke = |p: &Pipe| (0..p.n()).map(|i| {
        let w = p.prim(i);
        0.5 * w.rho * w.u * w.u * p.volume(i)
    }).sum::<f64>();
    let window = 2.0 / 347.0;
    let mut means = vec![];
    for _ in 0..4 {
        let (mut s, mut c) = (0.0, 0.0);
        let t1 = p.time() + window;
        while p.time() < t1 {
            p.step_once(f64::INFINITY).unwrap();
            s += ke(&p);
            c += 1.0;
        }
        means.push(s / c);
    }
    println!("K-37 運動エネルギーの平均：{means:?}");
    assert!(means.windows(2).all(|w| w[1] < w[0]));
}

/// K-38：熱は温度の高い側から低い側へ．T = T_w で 0．熱伝達率は下限を下回らない．
#[test]
fn k38_e_f04_e_f05_heat_direction() {
    let g = air();
    let fr = Friction { kf: 1.0, f_re: 16.0 };
    let ht = Heat { kh: 1.0, tw: 500.0 };
    let lam = 3.66 * g.cp() * g.mu / (g.pr * 0.02);
    for u in [0.0, 0.5, 30.0, 300.0] {
        for t in [300.0, 500.0, 900.0] {
            let h = hi4_core::wall::heat_coeff(&g, Some(&fr), &ht, 1.0, u, 0.02);
            assert!(h >= lam * (1.0 - 1e-15) && h.is_finite());
            let q = hi4_core::wall::heat_flux(h, ht.tw, t);
            assert!(q * (ht.tw - t) >= 0.0 && (t != ht.tw || q == 0.0));
        }
    }
}

fn wall_temp_error(n: usize) -> f64 {
    let (l, d) = (1.0, 0.01);
    let mut cfg = PipeConfig::uniform(air(), n, l, d);
    cfg.heat = Some(Heat { kh: 1.0, tw: 300.0 });
    let t_in = 600.0;
    cfg.left = vessel(1.0, P_ATM * 1.002, t_in);
    cfg.right = vessel(1.0, P_ATM, t_in);
    let mut p = pipe_with(cfg, |_| (rho_of(P_ATM, t_in), 0.0, P_ATM, y_air()));
    p.step(0.9).unwrap();
    let g = air();
    let temp = |w: &Prim| w.p / (w.rho * 287.0);
    let (w1, w2) = (p.prim(0), p.prim(n - 1));
    let h = 3.66 * g.cp() * g.mu / (g.pr * d);
    let st = h / (w1.rho * w1.u * g.cp());
    // 定常のエネルギーの式 dT0/dx = (4 St/D)(T_w − T)，T = T0 − u²/(2 c_p) を，セル 0 からセル n−1 まで積分する
    // （u はセルの値を線形に補間する．運動エネルギーを無視しない厳密な形．St は層流の熱伝達率で一定）
    let cp = g.cp();
    let uat = |x: f64| -> f64 {
        let j = ((x - p.x(0)) / p.config().dx[0]).floor().clamp(0.0, (n - 2) as f64) as usize;
        let s = (x - p.x(j)) / p.config().dx[0];
        p.prim(j).u * (1.0 - s) + p.prim(j + 1).u * s
    };
    let rhs = |x: f64, t0: f64| 4.0 * st / d * (300.0 - (t0 - uat(x).powi(2) / (2.0 * cp)));
    let (mut x, mut t0) = (p.x(0), temp(&w1) + w1.u * w1.u / (2.0 * cp));
    let m = 4000;
    let hx = (p.x(n - 1) - p.x(0)) / m as f64;
    for _ in 0..m {
        let k1 = rhs(x, t0);
        let k2 = rhs(x + 0.5 * hx, t0 + 0.5 * hx * k1);
        let k3 = rhs(x + 0.5 * hx, t0 + 0.5 * hx * k2);
        let k4 = rhs(x + hx, t0 + hx * k3);
        t0 += hx / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        x += hx;
    }
    let t2 = t0 - w2.u * w2.u / (2.0 * cp);
    println!("  壁温一定 n={n}: M {:.4} T_out {:.5} 式 {t2:.5}", w1.u / g.sound(w1.rho, w1.p), temp(&w2));
    ((temp(&w2) - t2) / (temp(&w1) - 300.0)).abs()
}

/// K-39：壁温が一定の管の定常の流れの温度の比（判定 B，次数 2）．格子は 12，24，48 セル（25，50，100 セルと同じ次数 1.96，1.98 で，テストの時間が 1/4．2026-12-02）．
#[test]
fn k39_e_f05_e_p03_wall_temperature() {
    let e = std::thread::scope(|sc| [12, 24, 48].map(|n| sc.spawn(move || wall_temp_error(n))).map(|h| h.join().unwrap()));
    judge_b("K-39 壁温が一定の管", e, 2.0, 1e-9);
}

fn rayleigh_error(n: usize) -> f64 {
    let (l, d) = (1.0, 0.02);
    let mut cfg = PipeConfig::uniform(air(), n, l, d);
    cfg.heat = Some(Heat { kh: 0.002, tw: 1.0e6 });
    cfg.left = vessel(1.0, 1.1 * P_ATM, T_ATM);
    cfg.right = vessel(1.0, P_ATM, T_ATM);
    let mut p = pipe_with(cfg, |_| (rho_of(P_ATM, T_ATM), 0.0, P_ATM, y_air()));
    // 定常に達したら止める（上限は 60 L/a．流量の 2 L/a ごとの相対の変化が 1e-12 以下）
    run_to_steady(&mut p, 2.0 * l / 347.0, 60.0 * l / 347.0, 1e-12, |p| p.prim(n - 1).rho * p.prim(n - 1).u);
    let g: f64 = 1.4;
    let cp = 1004.5;
    let (w1, w2) = (p.prim(0), p.prim(n - 1));
    let mach = |w: &Prim| w.u / (g * w.p / w.rho).sqrt();
    let t0 = |w: &Prim| w.p / (w.rho * 287.0) + w.u * w.u / (2.0 * cp);
    // セル 0 からセル n-1 までに壁から入った熱（定常）
    let gas = air();
    let ht = Heat { kh: 0.002, tw: 1.0e6 };
    let mut q = 0.0;
    for i in 0..n {
        let w = p.prim(i);
        let h = hi4_core::wall::heat_coeff(&gas, None, &ht, w.rho, w.u, d);
        let wt = if i == 0 || i == n - 1 { 0.5 } else { 1.0 };
        q += wt * 4.0 / d * h * (ht.tw - w.p / (w.rho * 287.0)) * p.volume(i);
    }
    let mdot = w1.rho * w1.u * p.config().area[0];
    let t02 = t0(&w1) + q / (mdot * cp);
    // Rayleigh：T0/T0* = 2(γ+1)M²/(1+γM²)² (1 + (γ−1)/2 M²)
    let r = |m: f64| 2.0 * (g + 1.0) * m * m / (1.0 + g * m * m).powi(2) * (1.0 + 0.5 * (g - 1.0) * m * m);
    let target = r(mach(&w1)) * t02 / t0(&w1);
    let (mut lo, mut hi) = (mach(&w1), 1.0);
    for _ in 0..100 {
        let m = 0.5 * (lo + hi);
        if r(m) < target { lo = m } else { hi = m }
    }
    println!("  Rayleigh n={n}: M1 {:.4} M2 {:.5} 式 {:.5}", mach(&w1), mach(&w2), 0.5 * (lo + hi));
    (mach(&w2) - 0.5 * (lo + hi)).abs()
}

/// K-40：熱を加えた一定の断面積の管の定常の流れ（Rayleigh．判定 B，次数 2）．
#[test]
fn k40_e_p03_rayleigh() {
    let e = std::thread::scope(|sc| [25, 50, 100].map(|n| sc.spawn(move || rayleigh_error(n))).map(|h| h.join().unwrap()));
    judge_b("K-40 Rayleigh の流れ", e, 2.0, 1e-9);
}

// ---------------------------------------------------------------- R-06（段階 1a の形）

/// K-43，K-44：成分は 0 以上 1 以下で，和は 1（判定 A）．
#[test]
fn k43_k44_e_p08_species_bounds() {
    let mut p = shock_tube(400, true);
    let mut worst = 0.0_f64;
    while p.time() < T_TUBE {
        p.step_once(f64::INFINITY).unwrap();
        for i in 0..p.n() {
            let w = p.prim(i);
            for y in w.y {
                assert!((-1e-15..=1.0 + 1e-15).contains(&y), "K-43：Y = {y}");
            }
            worst = worst.max((w.y[..4].iter().sum::<f64>() - 1.0).abs());
        }
    }
    judge_a("K-44 成分の和", worst, 16.0, 1.0);
}

/// K-45，K-46（段階 1a：同じ気体で温度だけが違う境目）：圧力と流速の乱れ（判定 C：ε_contact），境目の幅 6 セル以下．
#[test]
fn k45_k46_e_p11_contact() {
    // 境目が 50 セル進む格子（管の長さの半分を進むので N = 100）
    let n = 100;
    let (u0, p0) = (50.0, P_ATM);
    let cp = 1004.5;
    let mut cfg = closed(n, 1.0);
    let tin: f64 = 350.0;
    let t0 = tin + u0 * u0 / (2.0 * cp);
    cfg.left = EndConfig { psi: 1.0, p0: p0 * (t0 / tin).powf(3.5), t0, y0: y_air() };
    cfg.right = vessel(1.0, p0, 1000.0);
    let mut p = pipe_with(cfg, |x| {
        if x < 0.25 { (rho_of(p0, tin), u0, p0, y_air()) } else { (rho_of(p0, 1000.0), u0, p0, y_burned_air()) }
    });
    p.step(0.5 / u0).unwrap();
    let (mut dp, mut du) = (0.0_f64, 0.0_f64);
    for i in 0..n {
        let w = p.prim(i);
        dp = dp.max((w.p - p0).abs() / p0);
        du = du.max((w.u - u0).abs() / u0);
    }
    let yb: Vec<f64> = (0..n).map(|i| p.prim(i).y[2]).collect();
    let i10 = yb.iter().position(|&y| y > 0.1).unwrap();
    let i90 = yb.iter().position(|&y| y > 0.9).unwrap();
    println!("K-45 乱れ：圧力 {dp:.2e}，流速 {du:.2e}（設定 {EPS_CONTACT}）．K-46 境目の幅 {} セル", i90 - i10);
    assert!(dp <= EPS_CONTACT && du <= EPS_CONTACT);
    assert!(i90 - i10 <= 6, "K-46：境目の幅 {} セル", i90 - i10);
}

/// K-47（段階 1a：空気だけ．高い温度）：小振幅のパルスの進む速さ（判定 B，次数 2）．
#[test]
fn k47_e_h06_e_p11_pulse_speed_hot_air() {
    let e = [pulse_time_error(1000.0, 100), pulse_time_error(1000.0, 200), pulse_time_error(1000.0, 400)];
    judge_b("K-47 パルスの位置（1000 K）", e, 2.0, 1e-12);
}

// ---------------------------------------------------------------- 保存

/// 保存：閉じた管で，質量，全エネルギー，成分の質量が変わらない（判定 A）．
#[test]
fn conservation_closed_pipe() {
    let mut p = shock_tube(200, true);
    let a = p.totals();
    let mut steps = 0.0;
    while p.time() < T_TUBE {
        p.step_once(f64::INFINITY).unwrap();
        steps += 1.0;
    }
    let b = p.totals();
    for v in [0, 2, 3, 4, 5, 6] {
        judge_a(&format!("保存（量 {v}）"), b[v] - a[v], steps * 3.0 * (p.n() as f64 + 8.0), a[v].abs().max(1e-300));
    }
}



//! 段階 5a の物理テスト（S-20：コンプレッサ）．関数の名前は確かめることの番号（K-nn）で始める．

mod common;
use common::*;
use hi4_core::thermo::RealGas;
use hi4_core::turbo::{efficiency, energy_flows, head_coeff, head_slope, valve_flow, work_coeff, Side};
use hi4_core::{Compressor, CompressorConfig, Gas, System, SystemParts, VolumeConfig, VolumeInit, VolumeValve, Y_AIR};
use std::f64::consts::PI;

const P_ATM: f64 = 101_325.0;
const T_ATM: f64 = 298.15;
const BIG: f64 = 1e12;

fn rpm(n: f64) -> f64 {
    n * PI / 30.0
}

fn vol(name: &str, v: f64, p: f64, t: f64) -> (VolumeConfig, VolumeInit) {
    (VolumeConfig { name: name.into(), volume: v, wall: None }, VolumeInit { p, t, y: Y_AIR })
}

fn comp(inlet: usize, outlet: usize, omega: f64, mdot0: f64) -> Compressor {
    Compressor { inlet, outlet, cfg: CompressorConfig::default(), omega, mdot0 }
}

fn build(vols: Vec<(VolumeConfig, VolumeInit)>, comps: Vec<Compressor>, valves: Vec<VolumeValve>, real: bool) -> System {
    System::build(SystemParts { volumes: vols, compressors: comps, valves, real: real.then(RealGas::default), ..Default::default() }).unwrap()
}

/// K-01（判定 A）：入口と出口を圧力の変わらない大きい容積にし，回転数が一定（150 000 rpm）で負の傾きの側に収まった定常で，$p_{01}\Pi_c = p_2$ が丸めの大きさ．
#[test]
fn k01_e_c05_steady_pressure_ratio() {
    for real in [false, true] {
        let mut s = build(vec![vol("入口", BIG, P_ATM, T_ATM), vol("出口", BIG, 2.2 * P_ATM, 400.0)], vec![comp(0, 1, rpm(150e3), 0.1)], vec![], real);
        for _ in 0..2000 {
            s.step(5e-5).unwrap();
        }
        let c = s.compressor_state(0);
        let (pi_, po) = (s.volume_state(0).p, s.volume_state(1).p);
        println!("K-01（6 成分 {real}）：流量 {:.6} kg/s，Φ {:.5}，Ψ {:.5}，Π {:.6}，効率 {:.4}，動力 {:.1} W，修正流量 {:.6} kg/s", c.mdot, c.phi, c.psi, c.pi, c.eta, c.power, c.mdot_corr);
        assert!(c.phi > 2.0 * CompressorConfig::default().w, "負の傾きの側でない");
        judge_a(&format!("K-01 p01 Π − p2（6 成分 {real}）"), pi_ * c.pi - po, 64.0, po);
    }
}

/// K-02（判定 A）：E-C11 の曲線が Φ = 0 で Ψ0，Φ = 2W で Ψ0 + 2H，そこで傾き 0．上下限の境で連続．逆流の側と Φ = ±∞ で有限で上下限の中．
#[test]
fn k02_e_c11_head_curve() {
    let c = CompressorConfig::default();
    let top = c.psi_0 + 2.0 * c.h;
    assert_eq!(head_coeff(0.0, &c), c.psi_0, "K-02：Φ = 0 で Ψ0 でない");
    assert_eq!(head_coeff(2.0 * c.w, &c), top, "K-02：Φ = 2W で Ψ0 + 2H でない");
    assert_eq!(head_slope(0.0, &c), 0.0);
    assert_eq!(head_slope(2.0 * c.w, &c), 0.0);
    // 上の境（3 次式が 0 になる大流量の側）と下の境（Φ = −W で 3 次式が Ψ0 + 2H に戻る）で連続
    let (mut lo, mut hi) = (2.0 * c.w, 1.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if head_coeff(mid, &c) > 0.0 { lo = mid } else { hi = mid }
    }
    for b in [lo, -c.w] {
        let (l, r) = (head_coeff(b * (1.0 - 1e-12), &c), head_coeff(b * (1.0 + 1e-12), &c));
        println!("K-02 境 Φ {b:.6}：左 {l:.15}，右 {r:.15}");
        judge_a(&format!("K-02 境 Φ {b:.4} で連続"), l - r, 1e4, top);
    }
    for phi in [-10.0, -1.0, -0.05, -1e-9, 0.5, 10.0, 1e300, f64::INFINITY, f64::NEG_INFINITY] {
        let v = head_coeff(phi, &c);
        assert!(v.is_finite() && (0.0..=top).contains(&v), "K-02：Φ {phi} で Ψ {v} が上下限の外");
    }
}

/// 止まった過給機（S-20 のテストの 7．K-02 の組）：ω = 0 で Π = 1，P_c = 0，流量は p01 − p2 で動く気体の柱として有限．
#[test]
fn k02_e_c10_stopped_shaft() {
    let mut s = build(vec![vol("入口", 1e-3, 1.1 * P_ATM, T_ATM), vol("出口", 1e-3, P_ATM, T_ATM)], vec![comp(0, 1, 0.0, 0.0)], vec![], false);
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for _ in 0..4000 {
        s.step(1e-5).unwrap();
        let c = s.compressor_state(0);
        assert_eq!(c.pi, 1.0, "止まった過給機で Π ≠ 1");
        assert_eq!(c.power, 0.0, "止まった過給機で動力がある");
        lo = lo.min(c.mdot);
        hi = hi.max(c.mdot);
    }
    println!("止まった過給機：流量 {lo:.5}〜{hi:.5} kg/s，動力の積算 {}", s.compressor_work());
    assert!(lo < 0.0 && hi > 0.0 && lo.is_finite() && hi.is_finite(), "気体の柱が振動していない");
    assert_eq!(s.compressor_work(), 0.0);
}

/// K-03，K-04 の系：入口（大）→ コンプレッサ → 出口の容積 V2 → 弁 → 大気（大）．比熱が一定の気体．
struct Lin {
    gas: Gas,
    c: CompressorConfig,
    u: f64,
    rho01: f64,
    v2: f64,
    area: f64,
}

impl Lin {
    /// 圧力比（テストの側で独立に書いた E-C03，E-C06，E-C10，E-C11）
    fn pi(&self, m: f64) -> f64 {
        let phi = m / (self.rho01 * 0.25 * PI * self.c.d_c * self.c.d_c * self.u);
        let x = phi / self.c.w - 1.0;
        let psi = (self.c.psi_0 + self.c.h * (1.0 + 1.5 * x - 0.5 * x * x * x)).clamp(0.0, self.c.psi_0 + 2.0 * self.c.h);
        let g = self.gas.gamma;
        (1.0 + psi * self.u * self.u / (2.0 * self.gas.cp() * T_ATM)).powf(g / (g - 1.0))
    }
    /// 弁の流量（E-O01，E-O02）
    fn valve(&self, p2: f64, t2: f64) -> f64 {
        let g = self.gas.gamma;
        let r = P_ATM / p2;
        let rc = (2.0 / (g + 1.0)).powf(g / (g - 1.0));
        let psi = if r > rc { (2.0 * g / (g - 1.0) * (r.powf(2.0 / g) - r.powf((g + 1.0) / g))).sqrt() } else { g.sqrt() * (2.0 / (g + 1.0)).powf((g + 1.0) / (2.0 * (g - 1.0))) };
        self.area * p2 / (self.gas.r * t2).sqrt() * psi
    }
    /// 右辺 (ṁ, m2, U2)（E-C05，E-C07，E-C08 と容積の E-V01，E-V02）
    fn f(&self, x: [f64; 3]) -> [f64; 3] {
        let (m, m2, e2) = (x[0], x[1], x[2]);
        let t2 = e2 / (m2 * self.gas.cv());
        let p2 = m2 * self.gas.r * t2 / self.v2;
        let mt = self.valve(p2, t2);
        [(P_ATM * self.pi(m) - p2) * self.c.a_c / self.c.l_c, m - mt, m * (self.gas.cp() * T_ATM + self.c.sigma * self.u * self.u) - mt * self.gas.cp() * t2]
    }
    fn jac(&self, x: [f64; 3]) -> [[f64; 3]; 3] {
        let mut j = [[0.0; 3]; 3];
        for k in 0..3 {
            let h = 1e-6 * x[k].abs();
            let (mut a, mut b) = (x, x);
            a[k] += h;
            b[k] -= h;
            let (fa, fb) = (self.f(a), self.f(b));
            for i in 0..3 {
                j[i][k] = (fa[i] - fb[i]) / (2.0 * h);
            }
        }
        j
    }
}

type C = (f64, f64);
fn cm(a: C, b: C) -> C {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}
fn cs(a: C, b: C) -> C {
    (a.0 - b.0, a.1 - b.1)
}

/// 3 次の特性方程式の根（実根 1 つと複素の対を仮定．実根は挟み込み，残りは 2 次式）と，複素の固有値の固有ベクトル．
fn eig(j: &[[f64; 3]; 3]) -> (f64, C, [C; 3]) {
    let tr = j[0][0] + j[1][1] + j[2][2];
    let m2 = j[0][0] * j[1][1] - j[0][1] * j[1][0] + j[0][0] * j[2][2] - j[0][2] * j[2][0] + j[1][1] * j[2][2] - j[1][2] * j[2][1];
    let det = j[0][0] * (j[1][1] * j[2][2] - j[1][2] * j[2][1]) - j[0][1] * (j[1][0] * j[2][2] - j[1][2] * j[2][0]) + j[0][2] * (j[1][0] * j[2][1] - j[1][1] * j[2][0]);
    let p = |l: f64| l * l * l - tr * l * l + m2 * l - det;
    let (mut lo, mut hi) = (-1e9, 1e9);
    for _ in 0..400 {
        let mid = 0.5 * (lo + hi);
        if (p(mid) > 0.0) == (p(hi) > 0.0) { hi = mid } else { lo = mid }
    }
    let l1 = 0.5 * (lo + hi);
    // λ² + bλ + c = p(λ)/(λ − l1)
    let (b, c) = (l1 - tr, m2 - l1 * (tr - l1));
    let disc = b * b - 4.0 * c;
    assert!(disc < 0.0, "複素の固有値の対が無い（判別式 {disc}）");
    let lam = (-0.5 * b, 0.5 * (-disc).sqrt());
    // (J − λI) の 2 行の外積
    let row = |i: usize| -> [C; 3] { std::array::from_fn(|k| if i == k { (j[i][k] - lam.0, -lam.1) } else { (j[i][k], 0.0) }) };
    let (r0, r1) = (row(0), row(1));
    let v = [cs(cm(r0[1], r1[2]), cm(r0[2], r1[1])), cs(cm(r0[2], r1[0]), cm(r0[0], r1[2])), cs(cm(r0[0], r1[1]), cm(r0[1], r1[0]))];
    (l1, lam, v)
}

/// K-03，K-04 の 1 つの作動点：釣り合いの点と，振動の固有ベクトルの向きの摂動．`dt` ごとに，摂動した計算と摂動しない計算の差 d(t) を返す．
struct Point {
    lin: Lin,
    x: [f64; 3],
    p2: f64,
    t2: f64,
    l1: f64,
    lam: C,
    v: [C; 3],
}

fn point(n_rpm: f64, phi: f64, v2: f64) -> Point {
    let gas = Gas::air();
    let c = CompressorConfig::default();
    let u = 0.5 * c.d_c * rpm(n_rpm);
    let rho01 = P_ATM / (gas.r * T_ATM);
    let m = phi * rho01 * 0.25 * PI * c.d_c * c.d_c * u;
    let mut lin = Lin { gas, c, u, rho01, v2, area: 1.0 };
    let p2 = P_ATM * lin.pi(m);
    let t2 = T_ATM + c.sigma * u * u / gas.cp();
    lin.area = m / lin.valve(p2, t2);
    let m2 = p2 * v2 / (gas.r * t2);
    let x = [m, m2, m2 * gas.cv() * t2];
    let r = lin.f(x);
    assert!(r.iter().zip(&x).all(|(r, x)| r.abs() <= 1e-9 * x.abs().max(1.0) * 1e3), "釣り合いの点でない：{r:?}");
    let (l1, lam, mut v) = eig(&lin.jac(x));
    // ṁ の成分が実数 1 になるように
    let inv = {
        let (a, b) = v[0];
        let d = a * a + b * b;
        (a / d, -b / d)
    };
    for x in v.iter_mut() {
        *x = cm(*x, inv);
    }
    Point { lin, x, p2, t2, l1, lam, v }
}

impl Point {
    /// 摂動の大きさ s（ṁ の成分 s·ṁ*）．`dt` で `t_end` まで進め，各ステップの (t, d) を返す．
    fn run(&self, s: f64, dt: f64, t_end: f64) -> Vec<(f64, [f64; 3])> {
        let mk = |eps: f64| {
            let dx: [f64; 3] = std::array::from_fn(|k| eps * self.v[k].0);
            let (m, m2, e2) = (self.x[0] + dx[0], self.x[1] + dx[1], self.x[2] + dx[2]);
            let t2 = e2 / (m2 * self.lin.gas.cv());
            let p2 = m2 * self.lin.gas.r * t2 / self.lin.v2;
            let mut sys = System::build(SystemParts {
                volumes: vec![vol("入口", BIG, P_ATM, T_ATM), vol("出口", self.lin.v2, p2, t2), vol("大気", BIG, P_ATM, T_ATM)],
                compressors: vec![Compressor { inlet: 0, outlet: 1, cfg: self.lin.c, omega: 2.0 * self.lin.u / self.lin.c.d_c, mdot0: m }],
                valves: vec![VolumeValve { a: 1, b: 2, area: self.lin.area }],
                ..Default::default()
            })
            .unwrap();
            let mut out = vec![];
            let n = (t_end / dt).round() as usize;
            for _ in 0..n {
                sys.step(dt).unwrap();
                let q = sys.volume_totals(1);
                out.push((sys.time(), [sys.compressor_state(0).mdot, q[0], q[1]]));
            }
            out
        };
        let eps = s * self.x[0];
        let (a, b) = std::thread::scope(|sc| {
            let h = sc.spawn(|| mk(0.0));
            (mk(eps), h.join().unwrap())
        });
        a.iter().zip(&b).map(|(p, q)| (p.0, std::array::from_fn(|k| (p.1[k] - q.1[k]) / eps))).collect()
    }
    /// 線形の解 Re(e^{λt} v)（摂動の大きさで割ったもの）
    fn exact(&self, t: f64) -> [f64; 3] {
        let e = (self.lam.0 * t).exp();
        let w = (e * (self.lam.1 * t).cos(), e * (self.lam.1 * t).sin());
        std::array::from_fn(|k| cm(w, self.v[k]).0)
    }
}

/// K-03（判定 B．次数 3）：安定な点と不安定な点で，計算の安定・不安定が固有値の実部の符号と合い，1 周期の後の摂動が Re(e^{λt}v) に刻みの列で 3 次で収束する．
#[test]
fn k03_e_c05_linear_growth() {
    // 出口 3 L，150 000 rpm：Φ* 0.065（2W より大流量の側）は減衰する振動，0.055（2W より小流量の側）は成長する振動（固有値を Φ* と容積で調べて選んだ）
    for (phi, v2) in [(0.065, 3e-3), (0.055, 3e-3)] {
        let pt = point(150e3, phi, v2);
        let period = 2.0 * PI / pt.lam.1;
        println!("K-03 Φ* {phi}（出口 {} L，p2 {:.1} kPa，T2 {:.1} K）：固有値 {:.3}，{:.3} ± {:.3}i（周期 {:.3} ms）", v2 * 1e3, pt.p2 / 1e3, pt.t2, pt.l1, pt.lam.0, pt.lam.1, period * 1e3);
        // 摂動は ṁ* の 1e-6（小さくすると，摂動した計算としない計算の差を摂動で割る所の丸めの雑音が 1e-6 を超える．測った）
        let errs: [f64; 3] = [20.0, 40.0, 80.0].map(|n| {
            let d = pt.run(1e-6, period / n, period);
            let (t, x) = *d.last().unwrap();
            let ex = pt.exact(t);
            (0..3).map(|k| ((x[k] - ex[k]) / pt.v[k].0.abs().max(pt.v[k].1.abs())).abs()).fold(0.0, f64::max)
        });
        judge_b(&format!("K-03 Φ* {phi} の 1 周期の後の摂動"), errs, 3.0, 3e-6);
        // 安定・不安定：4 周期の後の ṁ の摂動の包絡
        let d = pt.run(1e-6, period / 80.0, 4.0 * period);
        let amp = |a: f64, b: f64| d.iter().filter(|(t, _)| *t >= a && *t <= b).map(|(_, x)| x[0].abs()).fold(0.0, f64::max);
        let (first, last) = (amp(0.0, period), amp(3.0 * period, 4.0 * period));
        println!("K-03 Φ* {phi}：1 周期目の振幅 {first:.4e}，4 周期目 {last:.4e}，固有値の実部 {:.3}", pt.lam.0);
        assert_eq!(last > first, pt.lam.0 > 0.0, "K-03：計算の安定・不安定が固有値と合わない");
    }
}

/// K-04（判定 B．次数 2）：同じ系の ṁ の摂動のゼロ交差（線形補間）から測った角振動数が，固有値の虚部に刻みの列で 2 次で収束する．
#[test]
fn k04_e_c05_angular_frequency() {
    let pt = point(150e3, 0.055, 3e-3);
    let period = 2.0 * PI / pt.lam.1;
    let errs: [f64; 3] = [20.0, 40.0, 80.0].map(|n| {
        let d = pt.run(1e-6, period / n, 3.2 * period);
        let mut cross = vec![];
        for w in d.windows(2) {
            let (a, b) = (w[0], w[1]);
            if a.1[0] > 0.0 && b.1[0] <= 0.0 {
                cross.push(a.0 + (b.0 - a.0) * a.1[0] / (a.1[0] - b.1[0]));
            }
        }
        let om = 2.0 * PI * (cross.len() - 1) as f64 / (cross.last().unwrap() - cross[0]);
        println!("K-04 刻み 周期/{n}：下向きのゼロ交差 {} 回，角振動数 {om:.4}（固有値 {:.4}）", cross.len(), pt.lam.1);
        (om - pt.lam.1).abs() / pt.lam.1
    });
    judge_b("K-04 角振動数", errs, 2.0, 1e-9);
}

/// K-05：出口の弁をほぼ閉じた深いサージ（200 000 rpm，0.2 s）で，流量が負になり，状態が有限で正のまま進む．比熱が一定の気体と 6 成分の気体．
#[test]
fn k05_e_c05_deep_surge_finite() {
    for real in [false, true] {
        let mut s = build(vec![vol("入口", BIG, P_ATM, T_ATM), vol("出口", 3e-3, P_ATM, T_ATM), vol("大気", BIG, P_ATM, T_ATM)], vec![comp(0, 1, rpm(200e3), 0.0)], vec![VolumeValve { a: 1, b: 2, area: 2e-5 }], real);
        let (mut lo, mut hi, mut pmax) = (f64::INFINITY, f64::NEG_INFINITY, 0.0f64);
        while s.time() < 0.2 {
            s.step(2e-5).unwrap();
            let c = s.compressor_state(0);
            let v = s.volume_state(1);
            assert!(c.mdot.is_finite() && v.p > 0.0 && v.t > 0.0 && v.p.is_finite() && v.t.is_finite(), "K-05：状態が有限で正でない");
            lo = lo.min(c.mdot);
            hi = hi.max(c.mdot);
            pmax = pmax.max(v.p);
        }
        println!("K-05（6 成分 {real}）：流量 {lo:.4}〜{hi:.4} kg/s，逆流の時間 {:.4} s，出口の圧力の最大 {:.1} kPa，温度 {:.1} K", s.compressor_reverse_time(0), pmax / 1e3, s.volume_state(1).t);
        assert!(lo < 0.0 && s.compressor_reverse_time(0) > 0.0, "K-05：逆流が起きていない");
    }
    // 入口を有限の容積（2 L．大気へ弁 5e-4 m² でつなぐ．空気清浄器と吸気の管の代わり）にして，逆流で戻る気体（σU² の仕事を受ける）が入口の容積をどこまで熱するかを記録する（判定しない．S-20 の手順 9）
    for n in [150e3, 200e3] {
        let mut s = build(
            vec![vol("入口", 2e-3, P_ATM, T_ATM), vol("出口", 3e-3, P_ATM, T_ATM), vol("大気", BIG, P_ATM, T_ATM)],
            vec![comp(0, 1, rpm(n), 0.0)],
            vec![VolumeValve { a: 1, b: 2, area: 2e-5 }, VolumeValve { a: 2, b: 0, area: 5e-4 }],
            false,
        );
        let (mut tmax, mut tsum, mut k, mut t2max) = (0.0f64, 0.0, 0, 0.0f64);
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        while s.time() < 0.3 {
            s.step(2e-5).unwrap();
            let (vi, vo) = (s.volume_state(0), s.volume_state(1));
            assert!(vi.t.is_finite() && vi.t > 0.0 && vi.p > 0.0, "K-05：入口の容積の状態が有限で正でない");
            if s.time() > 0.1 {
                tmax = tmax.max(vi.t);
                t2max = t2max.max(vo.t);
                tsum += vi.t;
                k += 1;
                let m = s.compressor_state(0).mdot;
                lo = lo.min(m);
                hi = hi.max(m);
            }
        }
        let su2 = CompressorConfig::default().sigma * (0.5 * CompressorConfig::default().d_c * rpm(n)).powi(2);
        println!(
            "K-05 入口 2 L（{:.0} krpm，σU² {:.1} kJ/kg = 比熱が一定で {:.1} K）：0.1〜0.3 s の入口の温度 平均 {:.1} K，最大 {tmax:.1} K，出口の温度の最大 {t2max:.1} K，流量 {lo:.4}〜{hi:.4} kg/s，逆流の割合 {:.3}",
            n / 1e3,
            su2 / 1e3,
            su2 / Gas::air().cp(),
            tsum / k as f64,
            s.compressor_reverse_time(0) / s.time()
        );
    }
}

/// 釣り合いの保存（判定 A）：閉じた系（入口の容積 → コンプレッサ → 出口の容積 → 弁 → 入口の容積．6 成分の気体）で，サージ（逆流）を含む運転で，
/// 質量と元素が変わらず，全エネルギーの変化が ∫P_c dt に合う．
#[test]
fn conservation_closed_loop_surge() {
    let g = RealGas::default();
    let mut s = build(vec![vol("入口", 5e-3, P_ATM, T_ATM), vol("出口", 3e-3, P_ATM, T_ATM)], vec![comp(0, 1, rpm(180e3), 0.0)], vec![VolumeValve { a: 1, b: 0, area: 1e-5 }], true);
    let a = s.totals();
    let n = 5000;
    for _ in 0..n {
        s.step(2e-5).unwrap();
    }
    let b = s.totals();
    let w = s.compressor_work();
    println!("保存：動力の積算 {w:.3} J，逆流の時間 {:.4} s，出口 {:.1} kPa", s.compressor_reverse_time(0), s.volume_state(1).p / 1e3);
    assert!(s.compressor_reverse_time(0) > 0.0, "逆流が無い（サージを含まない）");
    let n_ops = n as f64 * 3.0 * 50.0;
    judge_a("保存（質量）", b[0] - a[0], n_ops, a[0]);
    judge_a("保存（エネルギー − ∫P_c dt）", (b[1] - a[1]) - w, n_ops, a[1].abs() + w.abs());
    let elem = |t: &[f64; 8]| g.elements(&[t[2], t[3], t[4], t[5], t[6], t[7]]).0;
    let (ea, eb) = (elem(&a), elem(&b));
    for k in 0..4 {
        judge_a(&format!("保存（元素 {k}）"), eb[k] - ea[k], n_ops, ea.iter().cloned().fold(0.0, f64::max));
    }
}

/// 弁（S-20 の手順 8）：差圧が 0 のとき流量がちょうど 0，差圧が丸めの大きさのときも有限（平方根の中が丸めで負にならない）．
#[test]
fn k05_valve_zero_pressure_difference() {
    let g = Gas::air();
    let side = |p: f64| Side { p, t: 300.0, r: g.r, gamma: g.gamma };
    assert_eq!(valve_flow(1e-4, side(P_ATM), side(P_ATM)), 0.0);
    for d in [1e-12, 1e-9, -1e-12] {
        let m = valve_flow(1e-4, side(P_ATM * (1.0 + d)), side(P_ATM));
        assert!(m.is_finite(), "差圧 {d} で流量が有限でない");
    }
}

/// 設定の誤り（S-20 のテストの 8）．
#[test]
fn k05_compressor_config_errors() {
    let ok = |c: Compressor, v: Vec<VolumeValve>| System::build(SystemParts { volumes: vec![vol("a", 1e-3, P_ATM, T_ATM), vol("b", 1e-3, P_ATM, T_ATM)], compressors: vec![c], valves: v, ..Default::default() }).is_ok();
    let base = comp(0, 1, 1000.0, 0.0);
    assert!(ok(base, vec![]));
    let mut bad: Vec<Compressor> = vec![comp(0, 0, 1000.0, 0.0), comp(0, 5, 1000.0, 0.0), comp(0, 1, -1.0, 0.0), comp(0, 1, f64::NAN, 0.0), comp(0, 1, 1000.0, f64::INFINITY)];
    for f in [|c: &mut CompressorConfig| c.d_c = 0.0, |c: &mut CompressorConfig| c.l_c = -1.0, |c: &mut CompressorConfig| c.a_c = f64::NAN, |c: &mut CompressorConfig| c.sigma = 0.0, |c: &mut CompressorConfig| c.w = 0.0, |c: &mut CompressorConfig| c.h = -0.1, |c: &mut CompressorConfig| c.psi_0 = -1.0] {
        let mut c = base;
        f(&mut c.cfg);
        bad.push(c);
    }
    for c in bad {
        assert!(!ok(c, vec![]), "設定の誤りを通した：{c:?}");
    }
    assert!(!ok(base, vec![VolumeValve { a: 0, b: 0, area: 1e-4 }]));
    assert!(!ok(base, vec![VolumeValve { a: 0, b: 1, area: -1e-4 }]));
    let mut s = System::build(SystemParts { volumes: vec![vol("a", 1e-3, P_ATM, T_ATM), vol("b", 1e-3, P_ATM, T_ATM)], compressors: vec![base], valves: vec![VolumeValve { a: 0, b: 1, area: 0.0 }], ..Default::default() }).unwrap();
    assert!(s.set_compressor_speed(0, -1.0).is_err() && s.set_valve_area(0, f64::NAN).is_err());
}



/// 逆流の切り替わり（E-C07，E-C08．S-20 の手順 6 の 2．利用者の確認）：容積へのエネルギーの流れは ṁ_c = 0 の両側で 0 へ連続し，2 つの和はいつも P_c = |ṁ_c| σ_c U_c²．
/// 深いサージ（K-05 の運転）の中でも，ṁ_c が 0 をまたぐステップで出口の容積の温度の変化が，ほかのステップの変化の最大を超えない．
#[test]
fn k05_e_c07_e_c08_reverse_switch_continuous() {
    let (h01, h2, sigma, u) = (3.0e5, 4.5e5, 0.85, 400.0);
    for m in [1e-3, 1e-9, 1e-15, 0.0, -1e-15, -1e-9, -1e-3] {
        let (a, b) = energy_flows(m, h01, h2, sigma, u);
        let p = m.abs() * sigma * u * u;
        println!("ṁ {m:+e}：入口へ {a:+.6e} W，出口へ {b:+.6e} W，和 − P_c {:+.3e}", a + b - p);
        judge_a(&format!("E-C08 ṁ {m:e} の和 = P_c"), a + b - p, 4.0, (h01 + h2 + sigma * u * u) * m.abs());
        assert!(a.abs() <= 2.0 * m.abs() * (h2 + sigma * u * u) && b.abs() <= 2.0 * m.abs() * (h2 + sigma * u * u), "ṁ → 0 で流れが 0 へ近づかない");
    }
    let mut s = build(vec![vol("入口", BIG, P_ATM, T_ATM), vol("出口", 3e-3, P_ATM, T_ATM), vol("大気", BIG, P_ATM, T_ATM)], vec![comp(0, 1, rpm(200e3), 0.0)], vec![VolumeValve { a: 1, b: 2, area: 2e-5 }], false);
    let (mut dt_cross, mut dt_other, mut n_cross) = (0.0f64, 0.0f64, 0);
    let (mut m_prev, mut t_prev) = (s.compressor_state(0).mdot, s.volume_state(1).t);
    while s.time() < 0.1 {
        s.step(2e-5).unwrap();
        let (m, t) = (s.compressor_state(0).mdot, s.volume_state(1).t);
        let d = (t - t_prev).abs();
        if (m > 0.0) != (m_prev > 0.0) {
            dt_cross = dt_cross.max(d);
            n_cross += 1;
        } else {
            dt_other = dt_other.max(d);
        }
        (m_prev, t_prev) = (m, t);
    }
    println!("ṁ_c が 0 をまたいだステップ {n_cross} 回：出口の温度の変化の最大 {dt_cross:.4} K（ほかのステップの最大 {dt_other:.4} K）");
    assert!(n_cross >= 2 && dt_cross <= dt_other, "ṁ_c が 0 をまたぐステップで出口の温度が跳ねた");
}

/// 標準の設定（S-31）のコンプレッサの定数．
fn standard_comp() -> CompressorConfig {
    hi4_core::Inline4::standard_turbo().turbo.unwrap().comp
}

/// K-148（判定 A）：仕事の係数（E-C12）と効率（E-C04）．
/// (1) k_λ = 0 で，仕事の係数が流量によらず σ_c（逆流，流量係数が無限大でも）．
/// (2) k_λ > 0 で，流量係数の 1 次式で下がり，σ_c/k_λ から先は 0，逆流の側は σ_c．
/// (3) 標準の設定の定数は k_λ > 0 で，揚程係数が正の全部の流量係数で 0 ≤ η_c < 1（効率は流量係数だけの関数）．
/// (4) どこかで η_c ≥ 1 になる定数は，設定の誤り（逆流の側で超える，順流の側で仕事の係数が先に落ちる）．
#[test]
fn k148_e_c04_e_c12_work_coefficient() {
    let c0 = CompressorConfig::default();
    for phi in [f64::NEG_INFINITY, -1.0, -0.03, 0.0, 0.03, 0.06, 0.2, 5.0, f64::INFINITY] {
        assert_eq!(work_coeff(phi, &c0).to_bits(), c0.sigma.to_bits(), "K-148：k_λ = 0 で仕事の係数が σ_c でない（Φ {phi}）");
    }
    let c = CompressorConfig { k_lambda: 2.0, ..c0 };
    for phi in [0.0, 0.01, 0.1, 0.3, c.sigma / c.k_lambda] {
        judge_a(&format!("K-148 λ_c（Φ {phi}）"), work_coeff(phi, &c) - (c.sigma - c.k_lambda * phi), 4.0, 1.0);
    }
    for phi in [c.sigma / c.k_lambda * 1.001, 1.0, 1e6, f64::INFINITY] {
        assert_eq!(work_coeff(phi, &c), 0.0, "K-148：σ_c/k_λ から先で 0 でない（Φ {phi}）");
    }
    for phi in [-1e-9, -0.05, -3.0, f64::NEG_INFINITY] {
        assert_eq!(work_coeff(phi, &c).to_bits(), c.sigma.to_bits(), "K-148：逆流の側で σ_c でない（Φ {phi}）");
    }
    // 標準の設定の定数：全部の流量係数で 0 ≤ η_c < 1
    let cs = standard_comp();
    assert!(cs.k_lambda > 0.0 && cs.valid(), "K-148：標準の設定の定数が，流量とともに下がる仕事の係数になっていない（{cs:?}）");
    let (mut eta_max, mut phi_at) = (0.0f64, 0.0);
    for k in -20_000..=40_000 {
        let phi = k as f64 * 1e-5;
        let eta = efficiency(phi, &cs);
        assert!((0.0..1.0).contains(&eta), "K-148：標準の設定の定数で η_c = {eta}（Φ {phi}）");
        if eta > eta_max {
            (eta_max, phi_at) = (eta, phi);
        }
    }
    println!("K-148 標準の設定の定数：効率の最大 {eta_max:.4}（Φ_c {phi_at:.4}）．Φ_c 0.066 で {:.4}，0.20 で {:.4}", efficiency(0.066, &cs), efficiency(0.20, &cs));
    // 設定の誤り：逆流の側（Ψ_0 + 2H ≥ 2σ_c），順流の側（仕事の係数が揚程より先に落ちる）
    let ok = |cfg: CompressorConfig| System::build(SystemParts { volumes: vec![vol("a", 1e-3, P_ATM, T_ATM), vol("b", 1e-3, P_ATM, T_ATM)], compressors: vec![Compressor { inlet: 0, outlet: 1, cfg, omega: 1000.0, mdot0: 0.0 }], ..Default::default() }).is_ok();
    assert!(ok(c0) && ok(cs));
    for (name, bad) in [("逆流の側", CompressorConfig { sigma: 0.5, ..c0 }), ("順流の側", CompressorConfig { k_lambda: 12.0, ..c0 }), ("順流の側（標準の定数で傾きだけ大きい）", CompressorConfig { k_lambda: 4.5, ..cs }), ("傾きが負", CompressorConfig { k_lambda: -1.0, ..c0 }), ("傾きが NaN", CompressorConfig { k_lambda: f64::NAN, ..c0 })] {
        assert!(!bad.valid() && !ok(bad), "K-148：効率が 1 以上になる定数を通した（{name}：{bad:?}）");
    }
}

/// K-05（S-20 のテストの 10）：深いサージの運転を，標準の設定（S-31）のコンプレッサの定数で行う．流量が負になっても，状態が有限で正のまま進む．
#[test]
fn k05_e_c12_deep_surge_standard_constants() {
    for real in [false, true] {
        let c = Compressor { inlet: 0, outlet: 1, cfg: standard_comp(), omega: rpm(200e3), mdot0: 0.0 };
        let mut s = build(vec![vol("入口", BIG, P_ATM, T_ATM), vol("出口", 3e-3, P_ATM, T_ATM), vol("大気", BIG, P_ATM, T_ATM)], vec![c], vec![VolumeValve { a: 1, b: 2, area: 2e-5 }], real);
        let (mut lo, mut hi, mut pmax, mut eta_hi) = (f64::INFINITY, f64::NEG_INFINITY, 0.0f64, 0.0f64);
        while s.time() < 0.2 {
            s.step(2e-5).unwrap();
            let c = s.compressor_state(0);
            let v = s.volume_state(1);
            assert!(c.mdot.is_finite() && c.power >= 0.0 && v.p > 0.0 && v.t > 0.0 && v.p.is_finite() && v.t.is_finite(), "K-05（標準の定数）：状態が有限で正でない");
            assert!((0.0..1.0).contains(&c.eta), "K-05（標準の定数）：η_c = {}（ṁ_c {}）", c.eta, c.mdot);
            lo = lo.min(c.mdot);
            hi = hi.max(c.mdot);
            pmax = pmax.max(v.p);
            eta_hi = eta_hi.max(c.eta);
        }
        println!("K-05 標準の定数（6 成分 {real}）：流量 {lo:.4}〜{hi:.4} kg/s，逆流の時間 {:.4} s，出口の圧力の最大 {:.1} kPa，効率の最大 {eta_hi:.3}", s.compressor_reverse_time(0), pmax / 1e3);
        assert!(lo < 0.0 && s.compressor_reverse_time(0) > 0.0, "K-05（標準の定数）：逆流が起きていない");
    }
}

/// 測ること（S-20 の 1〜3．予測として記録．判定しない）．
#[test]
#[ignore]
fn measure_compressor() {
    // 1. map：出口の弁の面積を変えた定常の作動点（比熱が一定と 6 成分）
    for real in [false, true] {
        for n in [50e3, 100e3, 150e3, 200e3] {
            let mut row = vec![];
            for area in [4e-4, 2e-4, 1e-4, 6e-5] {
                let mut s = build(vec![vol("入口", BIG, P_ATM, T_ATM), vol("出口", 3e-3, P_ATM, T_ATM), vol("大気", BIG, P_ATM, T_ATM)], vec![comp(0, 1, rpm(n), 0.0)], vec![VolumeValve { a: 1, b: 2, area }], real);
                while s.time() < 0.3 {
                    s.step(2e-5).unwrap();
                }
                // 最後の 0.05 s の振れ
                let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
                let mut last = s.compressor_state(0);
                while s.time() < 0.35 {
                    s.step(2e-5).unwrap();
                    last = s.compressor_state(0);
                    lo = lo.min(last.mdot);
                    hi = hi.max(last.mdot);
                }
                let tag = if hi - lo > 1e-6 * hi.abs().max(1e-6) { format!("振動 {lo:.3}〜{hi:.3}") } else { "定常".into() };
                row.push(format!("A {:.0e}：ṁ {:.4} kg/s，Π {:.3}，η {:.3}，Φ {:.3}（{tag}）", area, last.mdot, last.pi, last.eta, last.phi));
            }
            println!("map（6 成分 {real}）{:.0} krpm：{}", n / 1e3, row.join("；"));
        }
    }
    // 2. 振動の始まり（Hopf の点）：線形の解析（固有値の実部が 0 になる Φ*）と，計算で振動が残る弁の面積
    let re = |phi: f64| point(150e3, phi, 3e-3).lam.0;
    let (mut a, mut b) = (0.055, 0.065);
    for _ in 0..60 {
        let m = 0.5 * (a + b);
        if re(m) > 0.0 { a = m } else { b = m }
    }
    let ph = point(150e3, 0.5 * (a + b), 3e-3);
    println!("Hopf の点（線形）：Φ* {:.5}，弁の面積 {:.4e} m²，ṁ* {:.4} kg/s，角振動数 {:.1} rad/s", 0.5 * (a + b), ph.lin.area, ph.x[0], ph.lam.1);
    for f in [1.02, 0.98] {
        let area = ph.lin.area * f;
        let mut s = build(vec![vol("入口", BIG, P_ATM, T_ATM), vol("出口", 3e-3, ph.p2, ph.t2), vol("大気", BIG, P_ATM, T_ATM)], vec![comp(0, 1, rpm(150e3), ph.x[0] * 1.01)], vec![VolumeValve { a: 1, b: 2, area }], false);
        let mut amp = vec![];
        for k in 0..4 {
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            while s.time() < 0.05 * (k + 1) as f64 {
                s.step(2e-5).unwrap();
                let m = s.compressor_state(0).mdot;
                lo = lo.min(m);
                hi = hi.max(m);
            }
            amp.push(hi - lo);
        }
        println!("弁の面積 Hopf × {f}：ṁ の振れ幅（50 ms ごと）{amp:?}");
    }
    // 3. 深いサージの周期と逆流の割合（150 000 rpm，出口 3 L）
    for area in [2e-5, 1e-5] {
        let mut s = build(vec![vol("入口", BIG, P_ATM, T_ATM), vol("出口", 3e-3, P_ATM, T_ATM), vol("大気", BIG, P_ATM, T_ATM)], vec![comp(0, 1, rpm(150e3), 0.0)], vec![VolumeValve { a: 1, b: 2, area }], false);
        while s.time() < 0.2 {
            s.step(2e-5).unwrap();
        }
        let (r0, t0) = (s.compressor_reverse_time(0), s.time());
        let mut ups = vec![];
        let mut prev = s.compressor_state(0).mdot;
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        while s.time() < 0.6 {
            s.step(2e-5).unwrap();
            let m = s.compressor_state(0).mdot;
            if prev < 0.0 && m >= 0.0 {
                ups.push(s.time());
            }
            lo = lo.min(m);
            hi = hi.max(m);
            prev = m;
        }
        let per = if ups.len() > 1 { (ups.last().unwrap() - ups[0]) / (ups.len() - 1) as f64 } else { f64::NAN };
        println!("深いサージ（弁 {area:.0e} m²）：周期 {:.2} ms，逆流の割合 {:.3}，ṁ {lo:.4}〜{hi:.4} kg/s，出口 {:.1} kPa", per * 1e3, (s.compressor_reverse_time(0) - r0) / (s.time() - t0), s.volume_state(1).p / 1e3);
    }
    // 4. 速さ
    for real in [false, true] {
        let mut s = build(vec![vol("入口", BIG, P_ATM, T_ATM), vol("出口", 3e-3, P_ATM, T_ATM), vol("大気", BIG, P_ATM, T_ATM)], vec![comp(0, 1, rpm(150e3), 0.0)], vec![VolumeValve { a: 1, b: 2, area: 1e-4 }], real);
        let t = std::time::Instant::now();
        for _ in 0..20000 {
            s.step(2e-5).unwrap();
        }
        println!("速さ（6 成分 {real}）：1 ステップ {:.2} µs（コンプレッサ 1，弁 1，容積 3）", t.elapsed().as_secs_f64() / 20000.0 * 1e6);
    }
}

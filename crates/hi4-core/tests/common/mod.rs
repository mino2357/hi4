//! 物理テストの道具：判定 A，B（Q-18 の仮の値），厳密解，管を作る道具．
#![allow(dead_code)]

use hi4_core::{EndConfig, Gas, Pipe, PipeConfig, Prim};

/// 判定 A の係数 $c$（Q-18 の仮の値）．
pub const C_A: f64 = 10.0;
/// 判定 B の余裕 $\delta$（Q-18 の仮の値）．
pub const DELTA_B: f64 = 0.3;
/// 名前を付けた設定の既定（S-01 の仮の値）．
pub const EPS_OVER: f64 = 0.01;
pub const EPS_CONTACT: f64 = 1e-3;

/// $\gamma_N = N\mathbf u/(1 - N\mathbf u)$．
pub fn gamma_n(n: f64) -> f64 {
    let u = f64::EPSILON * 0.5;
    n * u / (1.0 - n * u)
}

/// 判定 A：$\lvert r\rvert \le c\,\gamma_N S$．
pub fn judge_a(name: &str, r: f64, n_ops: f64, s: f64) {
    let bound = C_A * gamma_n(n_ops) * s;
    println!("{name}: 残差 {r:.3e}，上界 {bound:.3e}");
    assert!(r.abs() <= bound, "{name}：残差 {r:e} が上界 {bound:e} を超える");
}

/// 判定 B：3 つの格子（$h$，$h/2$，$h/4$）の誤差から求めた次数が $p - \delta$ 以上．
/// 誤差が丸めの大きさまで落ちているときは，次数を求めずに通す．
pub fn judge_b(name: &str, e: [f64; 3], p: f64, floor: f64) -> f64 {
    let o1 = (e[0] / e[1]).log2();
    let o2 = (e[1] / e[2]).log2();
    println!("{name}: 誤差 {:.3e} {:.3e} {:.3e}，次数 {o1:.2} {o2:.2}（求める {p}，余裕 {DELTA_B}）", e[0], e[1], e[2]);
    if e[2] <= floor {
        return o2;
    }
    assert!(o2 >= p - DELTA_B, "{name}：次数 {o2:.3} が {p} − {DELTA_B} より小さい（誤差 {e:?}）");
    o2
}

pub fn air() -> Gas {
    Gas::air()
}

pub fn y_air() -> [f64; 6] {
    hi4_core::Y_AIR
}

/// 既燃ガス（空気由来）だけの組成（段階 1a では受け身の印）．
pub fn y_burned_air() -> [f64; 6] {
    [0.0, 0.0, 1.0, 0.0, 0.0, 0.0]
}

/// 一様な管を，位置の関数 $(\rho, u, p)$ で初めの状態にして作る．
pub fn pipe_with(mut cfg: PipeConfig, f: impl Fn(f64) -> (f64, f64, f64, [f64; 6])) -> Pipe {
    // 比べるために，環境変数で制限関数を替えられる（既定は設定のまま）
    match std::env::var("HI4_LIMITER").as_deref() {
        Ok("va") => cfg.limiter = hi4_core::Limiter::VanAlbada,
        Ok("mc") => cfg.limiter = hi4_core::Limiter::Mc,
        _ => {}
    }
    // 比べるために，環境変数で CFL 数を替えられる（既定は設定のまま．S-31 の測ることの 4）
    if let Some(c) = std::env::var("HI4_CFL").ok().and_then(|v| v.parse().ok()) {
        cfg.cfl = c;
    }
    let n = cfg.dx.len();
    let mut x = 0.0;
    let init: Vec<Prim> = (0..n)
        .map(|i| {
            let xc = x + 0.5 * cfg.dx[i];
            x += cfg.dx[i];
            let (rho, u, p, y) = f(xc);
            Prim { rho, u, p, y }
        })
        .collect();
    Pipe::new(cfg, &init).expect("管の設定")
}

/// 大気の容器（開いた端）．
pub fn vessel(psi: f64, p0: f64, t0: f64) -> EndConfig {
    EndConfig { psi, p0, t0, y0: y_air() }
}

/// 厳密な Riemann 問題の解（Toro の 4 章）．$x/t$ での $(\rho, u, p)$．
pub struct Riemann {
    pub g: f64,
    pub l: (f64, f64, f64),
    pub r: (f64, f64, f64),
    pub ps: f64,
    pub us: f64,
}

impl Riemann {
    pub fn new(g: f64, l: (f64, f64, f64), r: (f64, f64, f64)) -> Self {
        let f = |p: f64, s: (f64, f64, f64)| -> (f64, f64) {
            let (rho, _, pk) = s;
            let a = (g * pk / rho).sqrt();
            if p > pk {
                let aa = 2.0 / ((g + 1.0) * rho);
                let bb = (g - 1.0) / (g + 1.0) * pk;
                let q = (aa / (p + bb)).sqrt();
                ((p - pk) * q, q * (1.0 - 0.5 * (p - pk) / (bb + p)))
            } else {
                let pr = p / pk;
                (2.0 * a / (g - 1.0) * (pr.powf((g - 1.0) / (2.0 * g)) - 1.0), 1.0 / (rho * a) * pr.powf(-(g + 1.0) / (2.0 * g)))
            }
        };
        let du = r.1 - l.1;
        let mut p = 0.5 * (l.2 + r.2);
        for _ in 0..100 {
            let (fl, dl) = f(p, l);
            let (fr, dr) = f(p, r);
            let dp = (fl + fr + du) / (dl + dr);
            p = (p - dp).max(1e-8);
            if dp.abs() < 1e-14 * p {
                break;
            }
        }
        let us = 0.5 * (l.1 + r.1) + 0.5 * (f(p, r).0 - f(p, l).0);
        Riemann { g, l, r, ps: p, us }
    }

    pub fn sample(&self, s: f64) -> (f64, f64, f64) {
        let g = self.g;
        let (ps, us) = (self.ps, self.us);
        let side = |w: (f64, f64, f64), dir: f64| -> (f64, f64, f64) {
            // dir = -1 は左の波，+1 は右の波
            let (rho, u, p) = w;
            let a = (g * p / rho).sqrt();
            if ps > p {
                let r = ps / p;
                let k = (g - 1.0) / (g + 1.0);
                let rhos = rho * (r + k) / (k * r + 1.0);
                let sh = u + dir * a * ((g + 1.0) / (2.0 * g) * r + (g - 1.0) / (2.0 * g)).sqrt();
                if dir * (s - sh) >= 0.0 { w } else { (rhos, us, ps) }
            } else {
                let rhos = rho * (ps / p).powf(1.0 / g);
                let as_ = a * (ps / p).powf((g - 1.0) / (2.0 * g));
                let head = u + dir * a;
                let tail = us + dir * as_;
                if dir * (s - head) >= 0.0 {
                    w
                } else if dir * (s - tail) <= 0.0 {
                    (rhos, us, ps)
                } else {
                    let c = 2.0 / (g + 1.0) - dir * (g - 1.0) / ((g + 1.0) * a) * (u - s);
                    let c = c.max(0.0);
                    let uu = 2.0 / (g + 1.0) * (-dir * a + (g - 1.0) / 2.0 * u + s);
                    (rho * c.powf(2.0 / (g - 1.0)), uu, p * c.powf(2.0 * g / (g - 1.0)))
                }
            }
        };
        if s <= us { side(self.l, -1.0) } else { side(self.r, 1.0) }
    }
}

/// 右へ進む単純波（等エントロピー）．初めの圧力 $p_0(1 + \varepsilon b(x))$．
pub struct SimpleWave {
    pub g: f64,
    pub rho0: f64,
    pub p0: f64,
    pub eps: f64,
    pub x0: f64,
    pub w: f64,
}

impl SimpleWave {
    pub fn a0(&self) -> f64 {
        (self.g * self.p0 / self.rho0).sqrt()
    }
    /// 初めの位置 $\xi$ の状態 $(\rho, u, p)$．
    pub fn at0(&self, xi: f64) -> (f64, f64, f64) {
        let b = (-((xi - self.x0) / self.w).powi(2)).exp();
        let p = self.p0 * (1.0 + self.eps * b);
        let rho = self.rho0 * (p / self.p0).powf(1.0 / self.g);
        let a = (self.g * p / rho).sqrt();
        (rho, 2.0 / (self.g - 1.0) * (a - self.a0()), p)
    }
    /// 時刻 $t$，位置 $x$ の厳密な状態（衝撃波ができる前）．
    pub fn at(&self, x: f64, t: f64) -> (f64, f64, f64) {
        let mut xi = x - self.a0() * t;
        for _ in 0..60 {
            let (rho, u, p) = self.at0(xi);
            let c = u + (self.g * p / rho).sqrt();
            let h = 1e-7 * self.w;
            let (r2, u2, p2) = self.at0(xi + h);
            let c2 = u2 + (self.g * p2 / r2).sqrt();
            let fx = xi + c * t - x;
            let d = 1.0 + (c2 - c) / h * t;
            let dxi = fx / d;
            xi -= dxi;
            if dxi.abs() < 1e-15 * (1.0 + x.abs()) {
                break;
            }
        }
        self.at0(xi)
    }
}

/// 一様な格子の管（閉端）．
pub fn closed(n: usize, length: f64) -> PipeConfig {
    PipeConfig::uniform(air(), n, length, 0.04)
}

/// 定常に達するまで進める（テストの時間を抑えるため）：`chunk` ずつ進め，`probe` の値の相対の変化が `tol` 以下になったら止める．上限は `t_max`．進めた時間を返す．
/// 定常の値を使う試験で，決まった長さを回す代わりに使う（止める条件は，判定に使う誤差より十分小さくする）．
#[allow(dead_code)]
pub fn run_to_steady(p: &mut Pipe, chunk: f64, t_max: f64, tol: f64, probe: impl Fn(&Pipe) -> f64) -> f64 {
    let mut t = 0.0;
    let mut prev = probe(p);
    while t < t_max {
        let d = chunk.min(t_max - t);
        p.step(d).unwrap();
        t += d;
        let v = probe(p);
        if (v - prev).abs() <= tol * v.abs().max(f64::MIN_POSITIVE) {
            break;
        }
        prev = v;
    }
    t
}

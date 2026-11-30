//! 段階 2c の物理テスト（S-07：触媒の担体，消音器，壁温）．
//! 関数の名前は確かめることの番号（K-nn）か保存の検査で始める．判定は `docs/model/README.md` の A，B，C．

mod common;
use common::*;
use hi4_core::pipe::SSP_RK3;
use hi4_core::thermo::{RealGas, Warm};
use hi4_core::wall::{self, Friction};
use hi4_core::{EndConfig, Gas, Heat, Pipe, PipeConfig, Prim, WallMass, NY};
use std::f64::consts::PI;

const P_ATM: f64 = 101_325.0;
const T_ATM: f64 = 300.0;
const R: f64 = 287.0;
const G: f64 = 1.4;

/// K-56 の 1 回：Mach 数の目安 `mach` の担体の定常の流れ．（相対の誤差，実際の Mach 数，Reynolds 数）を返す．
fn monolith_error(mach: f64) -> (f64, f64, f64) {
    let (n, l, d_h) = (40, 0.1, 1.0e-3);
    let gas = Gas::air();
    let mut cfg = PipeConfig::monolith(gas, n, l, 0.01, 0.8, d_h);
    // 出口の圧力に，式の損失と入口の動圧を足した圧力で押す
    let rho = P_ATM / (R * T_ATM);
    let u = mach * (G * R * T_ATM).sqrt();
    let dp = 2.0 * 14.2 * gas.mu * u * l / (d_h * d_h) + 0.5 * rho * u * u;
    cfg.left = EndConfig { psi: 1.0, p0: P_ATM + dp, t0: T_ATM, y0: y_air() };
    cfg.right = EndConfig { psi: 1.0, p0: P_ATM, t0: T_ATM, y0: y_air() };
    let mut p = Pipe::new(cfg, &vec![Prim { rho, u: 0.0, p: P_ATM, y: y_air() }; n]).unwrap();
    p.step(0.08).unwrap();
    let mut out = vec![Prim::default(); n];
    p.snapshot(&mut out).unwrap();
    let dx = l / n as f64;
    let lp = (n - 1) as f64 * dx;
    let w = out[n / 2];
    let re = w.rho * w.u * d_h / gas.mu;
    let f = 14.2 / re; // E-F02（層流）
    let expect = 4.0 * f * (lp / d_h) * 0.5 * w.rho * w.u * w.u;
    let got = out[0].p - out[n - 1].p;
    ((got - expect).abs() / expect, w.u / (G * w.p / w.rho).sqrt(), re)
}

/// K-56：担体の管の定常の流れの圧力損失が $4f(L/D_h)\rho u^2/2$ に，Mach 数の列で次数 1 で収束する（判定 B．S-07）．
#[test]
fn k56_e_f02_e_f03_monolith_loss() {
    let r = [0.04, 0.02, 0.01].map(monolith_error);
    for (e, m, re) in r {
        println!("K-56：Mach {m:.4}，Re {re:.1}，相対の誤差 {e:.4e}");
        assert!(re < 2300.0, "K-56：層流でない");
    }
    judge_b("K-56 担体の圧力損失（Mach の列）", r.map(|x| x.0), 1.0, 1e-12);
}

/// K-58，K-59 の壁 1 セル：気体の状態を一定にして，壁の関数（E-U01）を SSP-RK3 で進める．
struct WallCell {
    c_w: f64,
    a_i: f64,
    a_e: f64,
    h_c: f64,
    h_e: f64,
    t_amb: f64,
    t_gas: f64,
}

impl WallCell {
    fn rate(&self, tw: f64) -> f64 {
        let q_gas = wall::heat_flux(self.h_c, tw, self.t_gas) * self.a_i;
        wall::wall_rate(self.c_w, q_gas, self.h_e, self.a_e, self.t_amb, tw)
    }
    fn run(&self, tw0: f64, dt: f64, steps: usize) -> f64 {
        let mut tw = tw0;
        for _ in 0..steps {
            let t0 = tw;
            for &(a, b, _) in &SSP_RK3 {
                tw = a * t0 + b * (tw + dt * self.rate(tw));
            }
        }
        tw
    }
    fn tau(&self) -> f64 {
        self.c_w / (self.h_c * self.a_i + self.h_e * self.a_e)
    }
    fn t_eq(&self) -> f64 {
        (self.h_c * self.a_i * self.t_gas + self.h_e * self.a_e * self.t_amb) / (self.h_c * self.a_i + self.h_e * self.a_e)
    }
}

fn wall_cell() -> WallCell {
    // 気体：空気 900 K，流速 30 m/s，直径 40 mm（E-F04 の熱伝達率）
    let gas = Gas::air();
    let d = 0.04;
    let rho = P_ATM / (R * 900.0);
    let h_c = wall::heat_coeff(&gas, Some(&Friction { kf: 1.0, f_re: 16.0 }), &Heat { kh: 1.0, tw: 0.0 }, rho, 30.0, d);
    let dx = 0.01;
    let a_i = PI * d * dx;
    WallCell { c_w: 7850.0 * 500.0 * a_i * 0.002, a_i, a_e: a_i * (d + 0.004) / d, h_c, h_e: 15.0, t_amb: 300.0, t_gas: 900.0 }
}

/// K-58：釣り合いの壁温が $(h_c A_i T + h_e A_e T_{amb})/(h_c A_i + h_e A_e)$ で，そこで E-U01 の右辺が 0（判定 A）．
#[test]
fn k58_e_u01_wall_equilibrium() {
    let w = wall_cell();
    let tau = w.tau();
    let tw = w.run(300.0, tau / 20.0, 2000);
    println!("K-58：h_c {:.3} W/(m²·K)，時定数 {tau:.3} s，壁温 {tw:.9} K，式 {:.9} K", w.h_c, w.t_eq());
    judge_a("K-58 釣り合いの壁温", tw - w.t_eq(), 2000.0 * 3.0 * 10.0, w.t_eq());
    let s = w.h_c * w.a_i * w.t_gas.abs() + w.h_e * w.a_e * w.t_amb;
    judge_a("K-58 釣り合いでの右辺", w.rate(w.t_eq()) * w.c_w, 10.0, s);
}

/// K-59：壁温の変化の時定数が $C_w/(h_c A_i + h_e A_e)$ に収束する（判定 B．刻みの列で SSP-RK3 の 3 次）．
#[test]
fn k59_e_u01_wall_time_constant() {
    let w = wall_cell();
    let tau = w.tau();
    let (t0, teq) = (300.0, w.t_eq());
    let e = [10, 20, 40].map(|m| {
        let tw = w.run(t0, tau / m as f64, m);
        let tau_num = -tau / ((tw - teq) / (t0 - teq)).ln();
        println!("K-59：刻み τ/{m}：時定数 {tau_num:.9} s（式 {tau:.9} s）");
        (tau_num - tau).abs() / tau
    });
    judge_b("K-59 壁温の時定数", e, 3.0, 1e-12);
}

/// 当量比 1 の既燃ガス．
fn burned(g: &RealGas) -> [f64; NY] {
    let af = g.af_st();
    [0.0, 0.0, af / (1.0 + af), 1.0 / (1.0 + af), 0.0, 0.0]
}

/// 保存（気体と壁）：閉じた管に高温の既燃ガス（6 成分）．壁は熱容量あり．外側が断熱なら気体と壁の全エネルギーが変わらず，
/// 外へ放熱するなら，その変化が外へ出た熱の積算と合う（判定 A）．
#[test]
fn conservation_gas_and_wall() {
    let g = RealGas::default();
    for h_e in [0.0, 20.0] {
        let n = 50;
        let mut cfg = PipeConfig::uniform(air(), n, 0.5, 0.04);
        cfg.real = Some(g.clone());
        cfg.heat = Some(Heat { kh: 100.0, tw: 400.0 });
        cfg.wall_mass = Some(WallMass { thickness: 0.002, rho: 7850.0, c: 500.0, h_e, t_amb: 300.0 });
        let y = burned(&g);
        let mut w = Warm::default();
        let (p0, t0) = (3e5, 1500.0);
        let mut rho = p0 / (g.r_air() * t0);
        for _ in 0..50 {
            rho = p0 / (g.props(t0, rho, &y, &mut w).unwrap().r * t0);
        }
        // 左半分を高圧にして流れを作る
        let init: Vec<Prim> = (0..n).map(|i| if i < n / 2 { Prim { rho, u: 0.0, p: p0, y } } else { Prim { rho: rho / 3.0, u: 0.0, p: p0 / 3.0, y } }).collect();
        let mut p = Pipe::new(cfg, &init).unwrap();
        let total = |p: &Pipe| p.totals()[2] + p.wall_energy().0;
        let e0 = total(&p);
        let w0 = p.wall_energy().0;
        let mut steps = 0.0;
        while p.time() < 0.02 {
            p.step_once(f64::INFINITY).unwrap();
            steps += 1.0;
        }
        let (wall_e, qout) = p.wall_energy();
        let e1 = total(&p);
        let n_ops = steps * 3.0 * (n as f64 + 8.0);
        let scale = p.totals()[2].abs() + wall_e;
        println!("保存（h_e {h_e}）：壁が得た熱 {:.4e} J，外へ出た熱 {qout:.4e} J，壁温（中央）{:.4} K", wall_e - w0, p.wall_temperature(n / 2));
        assert!((wall_e - w0).abs() > 0.0, "壁と気体の熱のやりとりが無い");
        judge_a(&format!("保存（気体と壁．h_e {h_e}）"), e1 - e0 + qout, n_ops, scale);
    }
}

/// 測るだけ：管の中の断面積の段 1 つ（1 セルの段か，長さ HI4_TAPER [m] のなめらかな変化）を通るパルスの反射と透過．
#[test]
#[ignore]
fn measure_area_step() {
    // 断面積の段 1 つ（1 → m）を通るパルスの透過（式 2/(1+m)）と反射（(1−m)/(1+m)）
    for m in [4.0_f64, 0.25] {
        for n in [200, 400, 800] {
            let l = 2.0;
            let dx = l / n as f64;
            let d = 0.05;
            let mut cfg = PipeConfig::uniform(Gas::air(), n, l, d);
            let a0 = 0.25 * PI * d * d;
            let taper: f64 = std::env::var("HI4_TAPER").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0);
            for j in 0..=n {
                let x = j as f64 * dx - 1.0;
                let s = if taper > 0.0 { (x / taper + 0.5).clamp(0.0, 1.0) } else if j > n / 2 { 1.0 } else { 0.0 };
                cfg.area[j] = a0 * (1.0 + (m - 1.0) * s);
            }
            let (rho0, a) = (P_ATM / (R * T_ATM), (G * R * T_ATM).sqrt());
            let eps = 1e-4;
            let init: Vec<Prim> = (0..n)
                .map(|i| {
                    let x = (i as f64 + 0.5) * dx;
                    let dp = eps * P_ATM * (-((x - 0.5) / 0.1).powi(2)).exp();
                    Prim { rho: rho0 * (1.0 + dp / P_ATM).powf(1.0 / G), u: dp / (rho0 * a), p: P_ATM + dp, y: y_air() }
                })
                .collect();
            let mut p = Pipe::new(cfg, &init).unwrap();
            p.step(1.0 / a).unwrap();
            let mut out = vec![Prim::default(); n];
            p.snapshot(&mut out).unwrap();
            let (mut rr, mut tt) = (0.0_f64, 0.0_f64);
            for (i, w) in out.iter().enumerate() {
                let v = (w.p - P_ATM) / (eps * P_ATM);
                if i < n / 2 { if v.abs() > rr.abs() { rr = v } } else if v.abs() > tt.abs() { tt = v }
            }
            println!("m {m} n {n}：反射 {rr:.5}（式 {:.5}），透過 {tt:.5}（式 {:.5}）", (1.0 - m) / (1.0 + m), 2.0 / (1.0 + m));
        }
    }
}

/// 正弦の列の基本波の振幅：窓の中のサンプルに $c + a\sin kx + b\cos kx$ を最小二乗で当てはめる（サンプルが整数個の波長にそろわなくても偏らない）．
fn fit_amp(xs: &[f64], ps: &[f64], k: f64) -> f64 {
    let mut m = [[0.0; 4]; 3];
    for (x, p) in xs.iter().zip(ps) {
        let f = [1.0, (k * x).sin(), (k * x).cos()];
        for r in 0..3 {
            for c in 0..3 {
                m[r][c] += f[r] * f[c];
            }
            m[r][3] += f[r] * p;
        }
    }
    // ガウスの消去法（3 × 3．対角が大きい正定値）
    for c in 0..3 {
        for r in c + 1..3 {
            let f = m[r][c] / m[c][c];
            for k in c..4 {
                m[r][k] -= f * m[c][k];
            }
        }
    }
    let mut v = [0.0; 3];
    for r in (0..3).rev() {
        let mut s = m[r][3];
        for k in r + 1..3 {
            s -= m[r][k] * v[k];
        }
        v[r] = s / m[r][r];
    }
    (v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// 長い正弦の列（平らな部分 `flat` 波長，両端 1 波長ずつ余弦で立ち上げる）の圧力の変動．
fn train(x: f64, lam: f64, flat: f64) -> f64 {
    let s = x / lam;
    let e = if !(0.5..=2.5 + flat).contains(&s) {
        0.0
    } else if s < 1.5 {
        0.5 * (1.0 - (PI * (s - 0.5)).cos())
    } else if s > 1.5 + flat {
        0.5 * (1.0 - (PI * (2.5 + flat - s)).cos())
    } else {
        1.0
    };
    e * (2.0 * PI * s).sin()
}

/// K-57 の 1 回：上流の管，膨張室の管，下流の管を，枝 2 本の合流部でつなぐ．透過した列の基本波の振幅を返す．
fn transmitted_junction(m: f64, klc: f64, cpl: usize, flat: f64, eps: f64) -> f64 {
    transmitted_via(m, klc, cpl, flat, eps, false)
}

fn transmitted_via(m: f64, klc: f64, cpl: usize, flat: f64, eps: f64, volume: bool) -> f64 {
    use hi4_core::{JunctionConfig, Link, System};
    let lam = 0.8;
    let k = 2.0 * PI / lam;
    let lc = klc / k;
    let dx = lam / cpl as f64;
    let l_side = (3.0 + flat) * lam;
    let (n_up, n_c, n_dn) = ((l_side / dx).round() as usize, (lc / dx).round() as usize, (l_side / dx).round() as usize);
    let d = 0.05;
    let (rho0, a) = (P_ATM / (R * T_ATM), (G * R * T_ATM).sqrt());
    let wave = |x: f64| {
        let dp = eps * P_ATM * train(x, lam, flat);
        Prim { rho: rho0 * (1.0 + dp / P_ATM).powf(1.0 / G), u: dp / (rho0 * a), p: P_ATM + dp, y: y_air() }
    };
    let t_end = (l_side + lc) / a;
    // 窓：平らな部分の始まりから front 波長の後の 2 波長（膨張室の中の立ち上がりが収まった部分．利用者の指摘）．後ろには 3 波長の余裕を置く（flat = front + 5）．
    // 平らな部分は初めの列で [1.5λ, (1.5 + flat)λ]．l_side + lc だけ進むと，下流の管の原点から同じ位置に来る
    let front = flat - 5.0;
    let centre = (2.5 + front) * lam;
    let (xs, ps): (Vec<f64>, Vec<f64>) = {
        let up: Vec<Prim> = (0..n_up).map(|i| wave((i as f64 + 0.5) * dx)).collect();
        let rest = |n: usize| vec![Prim { rho: rho0, u: 0.0, p: P_ATM, y: y_air() }; n];
        let closed_end = Link::Fixed(EndConfig::closed());
        let j = |index: usize, phi: f64| Link::Junction { index, phi };
        let lim = |mut c: PipeConfig| {
            if std::env::var("HI4_K57_VA").is_ok() {
                c.limiter = hi4_core::Limiter::VanAlbada;
            }
            c
        };
        let pipes = vec![
            (lim(PipeConfig::uniform(Gas::air(), n_up, n_up as f64 * dx, d)), up),
            (lim(PipeConfig::uniform(Gas::air(), n_c, n_c as f64 * dx, d * m.sqrt())), rest(n_c)),
            (lim(PipeConfig::uniform(Gas::air(), n_dn, n_dn as f64 * dx, d)), rest(n_dn)),
        ];
        let mut s = if volume {
            use hi4_core::{VolumeConfig, VolumeInit};
            let v = 0.25 * PI * d * d * dx * (1.0 + m);
            let vol = |name: &str| (VolumeConfig { name: name.into(), volume: v, wall: None }, VolumeInit { p: P_ATM, t: T_ATM, y: y_air() });
            let l = |index: usize| Link::Volume { index, psi: 1.0 };
            System::new(pipes, vec![vol("入口"), vol("出口")], vec![[closed_end, l(0)], [l(0), l(1)], [l(1), closed_end]]).unwrap()
        } else {
            System::with_junctions(pipes, vec![], vec![JunctionConfig::new("入口"), JunctionConfig::new("出口")], vec![[closed_end, j(0, PI)], [j(0, 0.0), j(1, PI)], [j(1, 0.0), closed_end]]).unwrap()
        };
        s.step(t_end).unwrap();
        let mut out = vec![Prim::default(); n_dn];
        s.pipe_mut(2).snapshot(&mut out).unwrap();
        // 列の中央は，下流の管の原点（膨張室の出口）から centre の位置（l_side + lc だけ進んだ）
        (0..n_dn).map(|i| (i as f64 + 0.5) * dx).filter(|x| (x - centre).abs() < lam).map(|x| (x, out[((x / dx) - 0.5).round() as usize].p - P_ATM)).unzip()
    };
    fit_amp(&xs, &ps, k) / (eps * P_ATM)
}


/// K-57：膨張室（断面積の比 4．合流部でつなぐ形．S-07 の手順 2）の透過損失に，透過の振幅の比が次数 1 で収束する（判定 B）．
#[test]
fn k57_e_p02_e_j02_expansion_chamber() {
    let m: f64 = 4.0;
    let eps = std::env::var("HI4_K57_EPS").ok().and_then(|v| v.parse().ok()).unwrap_or(1e-4);
    let only_pi = std::env::var("HI4_K57_PI").is_ok();
    for klc in [PI / 4.0, PI / 2.0, PI] {
        if only_pi && klc < 3.0 {
            continue;
        }
        let flat: f64 = std::env::var("HI4_K57_FLAT").ok().and_then(|v| v.parse().ok()).unwrap_or(if klc > 3.0 { 15.0 } else { 9.0 });
        let tl = 10.0 * (1.0 + 0.25 * (m - 1.0 / m).powi(2) * klc.sin().powi(2)).log10();
        let exact = 10f64.powf(-tl / 20.0);
        let e = [64, 128, 256].map(|cpl| {
            let r = transmitted_junction(m, klc, cpl, flat, eps) / transmitted_junction(1.0, klc, cpl, flat, eps);
            println!("K-57 kLc {klc:.4}，波長あたり {cpl} セル：透過の比 {r:.6}（式 {exact:.6}，TL {:.4} dB，式 {tl:.4} dB）", -20.0 * r.log10());
            (r - exact).abs()
        });
        judge_b(&format!("K-57 透過の比（kLc = {klc:.4}）"), e, 1.0, 1e-9);
    }
}

/// 管の中の断面積の比の上限（S-07 の手順 2）：隣の面の比が 1.2 を超える管は作れない．保存の前提（なめらかな変化だけを管の中で扱う）．
#[test]
fn conservation_area_ratio_limit() {
    let mut cfg = PipeConfig::uniform(Gas::air(), 10, 1.0, 0.05);
    cfg.area[5] *= 1.25;
    assert!(Pipe::new(cfg.clone(), &vec![Prim { rho: 1.2, u: 0.0, p: P_ATM, y: y_air() }; 10]).is_err());
    cfg.area[5] = cfg.area[4] * 1.19;
    cfg.area[6] = cfg.area[5];
    cfg.area[7] = cfg.area[5];
    cfg.area[8] = cfg.area[5];
    cfg.area[9] = cfg.area[5];
    cfg.area[10] = cfg.area[5];
    assert!(Pipe::new(cfg, &vec![Prim { rho: 1.2, u: 0.0, p: P_ATM, y: y_air() }; 10]).is_ok());
}

/// 測るだけ：kL_c = π（膨張室の共鳴）での透過の比（合流部の形．HI4_K57_VA で制限関数を van Albada に）．
#[test]
#[ignore]
fn measure_k57_resonance() {
    let m: f64 = 4.0;
    for cpl in [64, 128] {
        let r = transmitted_via(m, PI, cpl, 15.0, 1e-4, false) / transmitted_via(1.0, PI, cpl, 15.0, 1e-4, false);
        println!("合流部の形（van Albada）：kLc π，{cpl} セル：比 {r:.6}（式 1）");
    }
}

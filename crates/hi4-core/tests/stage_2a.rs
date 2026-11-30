//! 段階 2a の物理テスト（S-05：容積と，管と容積のつなぎ）．
//! 関数の名前は確かめることの番号（K-nn）か保存の検査で始める．判定は `docs/model/README.md` の A，B，C．

mod common;
use common::*;
use hi4_core::thermo::{RealGas, Warm};
use hi4_core::{EndConfig, Link, Pipe, PipeConfig, Prim, System, SystemError, VolumeConfig, VolumeInit, NY};

const P_ATM: f64 = 101_325.0;
const T_ATM: f64 = 300.0;
const R: f64 = 287.0;
const G: f64 = 1.4;

fn vol(name: &str, v: f64) -> VolumeConfig {
    VolumeConfig { name: name.to_string(), volume: v, wall: None }
}

fn uniform_init(n: usize, p: f64, t: f64) -> Vec<Prim> {
    vec![Prim { rho: p / (R * t), u: 0.0, p, y: y_air() }; n]
}

/// K-50 の 1 回：開口の比 `psi`，管のセルの数 `n`．容積の圧力が初めて $p_0$ に達したときの，管と容積を合わせた質量で平均した温度を返す．
fn filling(psi: f64, n: usize) -> (f64, f64) {
    let (p0, t0, pi, ti) = (2.0 * P_ATM, 300.0, P_ATM, 300.0);
    let (len, v) = (0.2, 2.0e-3);
    let cfg = closed(n, len);
    let v_pipe: f64 = cfg.area[0] * len;
    let res = EndConfig { psi, p0, t0, y0: y_air() };
    let mut s = System::new(
        vec![(cfg, uniform_init(n, pi, ti))],
        vec![(vol("容積", v), VolumeInit { p: pi, t: ti, y: y_air() })],
        vec![[Link::Fixed(res), Link::Volume { index: 0, psi: 1.0 }]],
    )
    .unwrap();
    let mass = |s: &System| s.totals()[0];
    let mut last = (s.volume_state(0).p, mass(&s));
    let t_f = p0 / (pi / ti + (p0 - pi) / (G * t0));
    while s.time() < 20.0 {
        s.step_once(f64::INFINITY).unwrap();
        let (p, m) = (s.volume_state(0).p, mass(&s));
        if p >= p0 {
            // 圧力が p0 を横切る時点の質量（ステップの間は 1 次で補間）
            let th = (p0 - last.0) / (p - last.0);
            let m_x = last.1 + th * (m - last.1);
            let t_bar = p0 * (v + v_pipe) / (m_x * R);
            return (t_bar, t_f);
        }
        last = (p, m);
    }
    panic!("K-50：容積の圧力が p0 に達しない（ψ {psi}）");
}

/// K-50：断熱の充填．管と容積を合わせた質量で平均した温度が $T_f$ に，$\psi$ を 1/2 ずつ小さくした列で 2 次で収束する（判定 B．S-05）．
#[test]
fn k50_e_v02_e_v06_adiabatic_filling() {
    let e = [0.04, 0.02, 0.01].map(|psi| {
        let (tb, tf) = filling(psi, 20);
        println!("K-50 ψ {psi}：平均の温度 {tb:.6} K，T_f {tf:.6} K");
        (tb - tf).abs() / tf
    });
    judge_b("K-50 平均の温度（ψ の列）", e, 2.0, 1e-12);
    // 測ること（S-05 の 2）：格子を変えても誤差は減らない
    for n in [10, 20, 40] {
        let (tb, tf) = filling(0.02, n);
        println!("K-50 格子 {n}（ψ 0.02）：相対の誤差 {:.3e}", (tb - tf).abs() / tf);
    }
}

/// K-51 の 1 回：一端を大気に開いた管と容積の，最低次の振動の周期．
fn helmholtz_period(n: usize, l: f64, v: f64, k: f64) -> f64 {
    let cfg = closed(n, l);
    let eps = 1e-5;
    let p_of = |x: f64| P_ATM * (1.0 + eps * (k * x).sin());
    let init: Vec<Prim> = (0..n)
        .map(|i| {
            let x = (i as f64 + 0.5) * l / n as f64;
            let p = p_of(x);
            Prim { rho: P_ATM / (R * T_ATM) * (p / P_ATM).powf(1.0 / G), u: 0.0, p, y: y_air() }
        })
        .collect();
    let pv = p_of(l);
    let tv = T_ATM * (pv / P_ATM).powf((G - 1.0) / G);
    let atm = EndConfig { psi: 1.0, p0: P_ATM, t0: T_ATM, y0: y_air() };
    let mut s = System::new(vec![(cfg, init)], vec![(vol("容積", v), VolumeInit { p: pv, t: tv, y: y_air() })], vec![[Link::Fixed(atm), Link::Volume { index: 0, psi: 1.0 }]]).unwrap();
    let a = (G * R * T_ATM).sqrt();
    let t_end = 6.0 * 2.0 * std::f64::consts::PI / (k * a);
    let mut last = (0.0, s.volume_state(0).p - P_ATM);
    let mut cross = vec![];
    while s.time() < t_end {
        s.step_once(f64::INFINITY).unwrap();
        let x = s.volume_state(0).p - P_ATM;
        if last.1 < 0.0 && x >= 0.0 {
            cross.push(last.0 + (s.time() - last.0) * (-last.1) / (x - last.1));
        }
        last = (s.time(), x);
    }
    (cross[cross.len() - 1] - cross[0]) / (cross.len() - 1) as f64
}

/// K-51：Helmholtz 共鳴．$kL\tan(kL) = AL/V$ の最小の正の根から決まる $\omega = ka$ に収束する（判定 B，次数 2）．
#[test]
fn k51_e_v01_e_v08_helmholtz() {
    let (l, v) = (0.5, 1.0e-3);
    let area = closed(10, l).area[0];
    let c = area * l / v;
    // kL tan(kL) = c の最小の正の根（0 から π/2 の間．挟み込みの Newton 法）
    let (mut lo, mut hi) = (0.0, 0.5 * std::f64::consts::PI);
    for _ in 0..200 {
        let z = 0.5 * (lo + hi);
        if z * z.tan() < c { lo = z } else { hi = z }
    }
    let k = 0.5 * (lo + hi) / l;
    let a = (G * R * T_ATM).sqrt();
    let target = 2.0 * std::f64::consts::PI / (k * a);
    println!("K-51：kL {:.6}，周期 {target:.6e} s", k * l);
    let e = [25, 50, 100].map(|n| (helmholtz_period(n, l, v, k) - target).abs() / target);
    judge_b("K-51 Helmholtz の周期", e, 2.0, 1e-9);
}

/// 2 本の管（各 `n` セル，長さ `l`）を容積でつないだ系．外側の端は固定した容器．
fn two_pipes(n: usize, l: f64, v: f64) -> Result<System, SystemError> {
    let atm = EndConfig { psi: 1.0, p0: P_ATM, t0: T_ATM, y0: y_air() };
    System::new(
        vec![(closed(n, l), uniform_init(n, P_ATM, T_ATM)), (closed(n, l), uniform_init(n, P_ATM, T_ATM))],
        vec![(vol("集合部", v), VolumeInit { p: P_ATM, t: T_ATM, y: y_air() })],
        vec![[Link::Fixed(atm), Link::Volume { index: 0, psi: 1.0 }], [Link::Volume { index: 0, psi: 1.0 }, Link::Fixed(atm)]],
    )
}

/// K-52：下限（つながる管の端のセルの体積の和）より小さい容積は名前と下限の値を返して受け付けない．
/// 下限ちょうどの容積に圧力の比 3 の波を繰り返し入れても，管の 100 往復の時間まで正で有限のまま，容積の圧力の振れが増え続けない．
#[test]
fn k52_e_v01_small_volume() {
    let (n, l) = (50, 0.5);
    let cell = closed(n, l).area[0] * l / n as f64;
    let bound = 2.0 * cell;
    match two_pipes(n, l, bound * 0.999) {
        Err(SystemError::VolumeTooSmall { name, min }) => {
            println!("K-52：{name} の下限 {min:.6e} m³");
            assert_eq!(name, "集合部");
            assert!((min - bound).abs() <= 1e-12 * bound, "K-52：下限 {min:e}，期待 {bound:e}");
        }
        other => panic!("K-52：小さい容積を受け付けた {:?}", other.err()),
    }
    let mut s = two_pipes(n, l, bound).expect("K-52：下限ちょうどの容積を受け付けない");
    let a = (G * R * T_ATM).sqrt();
    let trip = 2.0 * l / a;
    let t_end = 100.0 * trip;
    let mut swing: Vec<(f64, f64)> = vec![];
    let mut k = 0;
    let (mut dm_max, mut dc_max, mut steps) = (0.0_f64, 0.0_f64, 0);
    while s.time() < t_end {
        // 1 往復ごとに，左の容器の圧力を 3 倍と 1 倍で切り替える
        let hi = ((s.time() / trip) as usize).is_multiple_of(2);
        if (s.time() / trip) as usize != k || s.steps() == 0 {
            k = (s.time() / trip) as usize;
            let p0 = if hi { 3.0 * P_ATM } else { P_ATM };
            s.set_fixed(0, true, EndConfig { psi: 1.0, p0, t0: T_ATM, y0: y_air() }).unwrap();
        }
        let m0 = s.volume_totals(0)[0];
        let c0 = s.pipe(0).prim(n - 1).rho;
        s.step_once(f64::INFINITY).expect("K-52：下限ちょうどの容積で止まった");
        // 測ること（S-05 の 3）：容積の質量と，端のセルの密度の，1 ステップの変化の割合の最大
        dm_max = dm_max.max((s.volume_totals(0)[0] - m0).abs() / m0);
        dc_max = dc_max.max((s.pipe(0).prim(n - 1).rho - c0).abs() / c0);
        steps += 1;
        let st = s.volume_state(0);
        assert!(st.p > 0.0 && st.p.is_finite() && st.rho > 0.0 && st.t > 0.0 && st.t.is_finite(), "K-52：容積の状態 {st:?}");
        swing.push((s.time(), st.p));
    }
    let band = |a: f64, b: f64| swing.iter().filter(|x| x.0 >= a * t_end && x.0 < b * t_end).map(|x| (x.1 - P_ATM).abs()).fold(0.0, f64::max);
    let (early, late) = (band(0.25, 0.5), band(0.75, 1.0));
    println!("K-52：容積の圧力の振れ 25〜50 % {early:.4e} Pa，75〜100 % {late:.4e} Pa．ステップ {steps}．1 ステップの変化の割合の最大：容積 {dm_max:.3e}，端のセル {dc_max:.3e}（比 {:.3}）", dm_max / dc_max);
    assert!(late <= 1.2 * early, "K-52：容積の圧力の振れが増え続ける（{early:e} → {late:e}）");
}

/// 当量比 1 の既燃ガス（基底の成分）．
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

/// 保存：閉じた系（左を閉じた管 → 容積 → 右を閉じた管）．6 成分の気体で反応あり．
/// 質量，全エネルギー，元素の量，CO と NO の収支が，系の全体で変わらない（判定 A）．
#[test]
fn conservation_system_reacting() {
    let g = RealGas::default();
    let mk = || {
        let mut c = PipeConfig::uniform(air(), 50, 0.5, 0.04);
        c.real = Some(g.clone());
        c.reactions = true;
        c
    };
    let yb = burned(&g);
    let mut s = System::new(
        vec![(mk(), real_init(&g, 50, 5e5, 2400.0, yb)), (mk(), real_init(&g, 50, 1e5, 400.0, y_air()))],
        vec![(vol("容積", 5e-4), VolumeInit { p: 1e5, t: 400.0, y: y_air() })],
        vec![[Link::Fixed(EndConfig::closed()), Link::Volume { index: 0, psi: 0.7 }], [Link::Volume { index: 0, psi: 1.0 }, Link::Fixed(EndConfig::closed())]],
    )
    .unwrap();
    let a = s.totals();
    let mut steps = 0.0;
    while s.time() < 2e-3 {
        s.step_once(f64::INFINITY).unwrap();
        steps += 1.0;
    }
    let b = s.totals();
    let elem = |t: &[f64; 8]| {
        let y: [f64; NY] = std::array::from_fn(|k| t[2 + k]);
        g.elements(&y).0
    };
    let (ea, eb) = (elem(&a), elem(&b));
    let n_ops = steps * 3.0 * (100.0 + 16.0);
    judge_a("保存（系の質量）", b[0] - a[0], n_ops, a[0]);
    judge_a("保存（系の全エネルギー）", b[1] - a[1], n_ops, a[1].abs().max(b[1].abs()) * 20.0);
    for i in 0..4 {
        judge_a(&format!("保存（系の元素 {i}）"), eb[i] - ea[i], n_ops, ea[i].abs().max(1e-300));
    }
    let pr = s.produced();
    println!("容積の状態 {:?}，反応で生じた CO {:.4e} kg，NO {:.4e} kg", s.volume_state(0), pr[0], pr[1]);
    assert!(s.volume_totals(0)[2 + 3] > 0.0, "既燃ガスが容積に入っていない");
    judge_a("保存（系の CO の収支）", b[6] - a[6] - pr[0], n_ops, b[6].abs() + pr[0].abs());
    judge_a("保存（系の NO の収支）", b[7] - a[7] - pr[1], n_ops, b[7].abs() + pr[1].abs());
}

/// 保存の前提：容積を使わない系（管 1 本と固定した容器 2 つ）が，`Pipe` と丸めまで同じ値になる（同じ演算．S-05 のテストの 5）．
#[test]
fn conservation_system_matches_single_pipe() {
    let n = 60;
    let mut cfg = closed(n, 1.0);
    cfg.left = EndConfig { psi: 0.5, p0: 2.0 * P_ATM, t0: 500.0, y0: y_burned_air() };
    cfg.right = EndConfig { psi: 1.0, p0: P_ATM, t0: T_ATM, y0: y_air() };
    let init = uniform_init(n, P_ATM, T_ATM);
    let mut p = Pipe::new(cfg.clone(), &init).unwrap();
    let (l, r) = (cfg.left, cfg.right);
    let mut s = System::new(vec![(cfg, init)], vec![], vec![[Link::Fixed(l), Link::Fixed(r)]]).unwrap();
    for _ in 0..500 {
        let d1 = p.step_once(f64::INFINITY).unwrap();
        let d2 = s.step_once(f64::INFINITY).unwrap();
        assert_eq!(d1.to_bits(), d2.to_bits());
    }
    for i in 0..n {
        let (a, b) = (p.prim(i), s.pipe(0).prim(i));
        assert!(a.rho.to_bits() == b.rho.to_bits() && a.u.to_bits() == b.u.to_bits() && a.p.to_bits() == b.p.to_bits(), "セル {i} が違う");
    }
}

//! 段階 5f の物理テスト（S-25：スロットルを急に閉じた過渡と再循環弁）．関数の名前は確かめることの番号（K-nn）で始める．

mod common;
use common::*;
use hi4_core::turbo::{recirc_update, throttle_psi, BoostControl, Shaft};
use hi4_core::{Compressor, CompressorConfig, Engine, Link, PipeConfig, Prim, Recirc, System, SystemParts, ThrottleMove, Turbine, TurbineConfig, VolumeConfig, VolumeInit, VolumeValve, VolumeWall, Y_AIR};
use std::f64::consts::PI;

const P_ATM: f64 = 101_325.0;
const CYCLE_T: f64 = 4.0 * PI / (3000.0 * PI / 30.0);

fn rpm(n: f64) -> f64 {
    n * PI / 30.0
}

fn vol(name: &str, v: f64, p: f64, t: f64, wall: Option<VolumeWall>) -> (VolumeConfig, VolumeInit) {
    (VolumeConfig { name: name.into(), volume: v, wall }, VolumeInit { p, t, y: Y_AIR })
}

/// 気筒の無い速い系（S-25 のテストの冒頭）．容積：0 大気，1 コンプレッサの入口，2 コンプレッサの出口，3 サージタンク，4 熱した容積，5 タービンの出口．
/// 管 0：吸気管（容積 2 → 容積 3．スロットルは容積 2 の側の端）．弁：0 吸気，1 機関の代わり，2 ウェイストゲート，3 尾管，4 再循環弁（容積 2 → 容積 1）．
fn parts(throttle: Option<ThrottleMove>, recirc: bool, closed: bool) -> SystemParts {
    let wall = (!closed).then_some(VolumeWall { h: 5e4, area: 0.05, tw: 1100.0 });
    let atm = if closed { 5e-3 } else { 1e12 };
    let n = 6;
    let mut pipe = (PipeConfig::uniform(air(), n, 0.3, 0.04), vec![Prim { rho: P_ATM / (air().r * 300.0), u: 0.0, p: P_ATM, y: Y_AIR }; n]);
    // 比べるために，環境変数で CFL 数を替えられる（既定は設定のまま．S-31 の測ることの 4）
    if let Some(c) = std::env::var("HI4_CFL").ok().and_then(|v| v.parse().ok()) {
        pipe.0.cfl = c;
    }
    let mut en = Engine::new(3000.0);
    en.theta0 = 0.0;
    let w0 = rpm(150e3);
    SystemParts {
        pipes: vec![pipe],
        links: vec![[Link::Volume { index: 2, psi: 1.0 }, Link::Volume { index: 3, psi: 1.0 }]],
        volumes: vec![vol("大気", atm, P_ATM, 300.0, None), vol("コンプレッサの入口", 5e-4, P_ATM, 300.0, None), vol("コンプレッサの出口", 1e-3, P_ATM, 300.0, None), vol("サージタンク", 1e-3, P_ATM, 300.0, None), vol("熱した容積", 5e-4, P_ATM, 1100.0, wall), vol("タービンの出口", 5e-4, P_ATM, 800.0, None)],
        valves: vec![VolumeValve { a: 0, b: 1, area: 3e-3 }, VolumeValve { a: 3, b: 4, area: 1e-3 }, VolumeValve { a: 4, b: 5, area: 0.0 }, VolumeValve { a: 5, b: 0, area: 3e-3 }, VolumeValve { a: 2, b: 1, area: 0.0 }],
        compressors: vec![Compressor { inlet: 1, outlet: 2, cfg: CompressorConfig::default(), omega: w0, mdot0: 0.0 }],
        turbines: vec![Turbine { inlet: 4, inlet2: None, outlet: 5, cfg: TurbineConfig { a_n: 1.75e-4, a_r: 3.5e-4, ..TurbineConfig::default() }, omega: w0 }],
        shafts: vec![Shaft { compressor: 0, turbine: 0, i_tc: Shaft::I_TC, eta_m: Shaft::ETA_M, omega0: w0 }],
        boost: Some(BoostControl { volume: 3, valve: 2, valve2: None, p_target: 150e3, a_max: BoostControl::A_MAX, k_wg: BoostControl::K_WG, on: true, k_p: 0.0, psi_wg: 0.0, throttle: None }),
        throttle,
        recirc: recirc.then_some(Recirc { valve: 4, up: 2, st: 3, a_max: Recirc::A_MAX, dp_open: Recirc::DP_OPEN, dp_close: Recirc::DP_CLOSE }),
        engine: Some(en),
        ..Default::default()
    }
}

fn closing() -> ThrottleMove {
    ThrottleMove { pipe: 0, left: true, psi0: 1.0, psi1: 0.05, t0: 0.03, t_th: 0.05 }
}

/// E-TH01 の形（判定 A．S-25 のテストの 1）：t0 で ψ0，t0 + t_th で ψ1 がちょうど．その間で単調，両端の速さが 0 の近く，前後で一定．
#[test]
fn k116_e_th01_throttle_shape() {
    let m = closing();
    assert_eq!(throttle_psi(&m, m.t0), m.psi0);
    assert_eq!(throttle_psi(&m, m.t0 + m.t_th), m.psi1);
    assert_eq!(throttle_psi(&m, m.t0 - 1.0), m.psi0);
    assert_eq!(throttle_psi(&m, m.t0 + m.t_th + 1.0), m.psi1);
    let mut prev = m.psi0;
    for k in 1..=1000 {
        let p = throttle_psi(&m, m.t0 + m.t_th * k as f64 / 1000.0);
        assert!(p <= prev, "E-TH01：単調でない");
        prev = p;
    }
    let h = 1e-6 * m.t_th;
    for t in [m.t0, m.t0 + m.t_th] {
        let v = (throttle_psi(&m, t + h) - throttle_psi(&m, t - h)) / (2.0 * h) * h;
        println!("E-TH01 t = {t}：1 刻みの変化 {v:.3e}");
        assert!(v.abs() <= 1e-9 * (m.psi1 - m.psi0).abs(), "E-TH01：端の速さが 0 の近くでない（1 次式なら 1 刻みの変化は 5e-7）");
    }
}

/// K-115（判定 A）：再循環弁が閉じているとき流量がちょうど 0（スロットルを動かさない運転）．作った圧力差の系列で，開閉が E-TH02 の条件どおり．
#[test]
fn k115_e_th02_e_th03_recirc_valve() {
    let (o, c) = (Recirc::DP_OPEN, Recirc::DP_CLOSE);
    let seq = [0.0, 25e3, 35e3, 25e3, 15e3, 9e3, 15e3, 31e3, 30e3, 10e3, 9.99e3];
    let want = [false, false, true, true, true, false, false, true, true, true, false];
    let mut open = false;
    for (dp, w) in seq.iter().zip(want) {
        open = recirc_update(open, *dp, o, c);
        assert_eq!(open, w, "K-115：圧力差 {dp} Pa で開閉が条件どおりでない");
    }
    let mut s = System::build(parts(None, true, false)).unwrap();
    for _ in 0..3 {
        s.step(CYCLE_T).unwrap();
        let (open, m, n_open, _) = s.recirc_state().unwrap();
        assert!(!open && m == 0.0 && n_open == 0, "K-115：閉じた再循環弁を流れた（開 {open}，流量 {m}）");
    }
}

/// K-116（S-25 のテストの 3）：過給した運転からスロットルを 1 から 0.05 へ 50 ms で閉じる過渡の間，状態が有限で正のまま進む（再循環弁ありと無し）．
#[test]
fn k116_e_th01_throttle_closing_finite() {
    for recirc in [true, false] {
        let mut s = System::build(parts(Some(closing()), recirc, false)).unwrap();
        let (mut pmax, mut lo, mut opens) = (0.0f64, f64::INFINITY, 0);
        while s.time() < 0.2 {
            s.step(CYCLE_T / 8.0).unwrap();
            for i in 0..6 {
                let v = s.volume_state(i);
                assert!(v.p > 0.0 && v.t > 0.0 && v.p.is_finite() && v.t.is_finite(), "K-116：容積 {i} の状態が有限で正でない");
            }
            for k in 0..6 {
                let p = s.pipe(0).prim(k);
                assert!(p.p > 0.0 && p.rho > 0.0 && p.p.is_finite(), "K-116：吸気管の状態が有限で正でない");
            }
            pmax = pmax.max(s.volume_state(2).p);
            lo = lo.min(s.compressor_state(0).mdot);
            if let Some((_, _, n, _)) = s.recirc_state() {
                opens = n;
            }
        }
        println!("K-116 再循環弁 {recirc}：スロットルの上流の容積の最大 {:.1} kPa，コンプレッサの流量の最小 {lo:.4} kg/s，逆流の時間 {:.4} s，弁が開いた回数 {opens}，{:.1} krpm", pmax / 1e3, s.compressor_reverse_time(0), s.shaft_state(0).0 * 30.0 / PI / 1e3);
        if recirc {
            assert!(opens > 0, "再循環弁が開いていない");
        }
    }
}

/// 保存（判定 A．S-25 のテストの 4）：閉じた速い系（大気の代わりに 5 L，壁の熱なし）で，スロットルを動かし再循環弁が開く運転の間，質量と成分が変わらず，
/// 気体の全エネルギーの変化と軸の仕事の和が −(1 − η_m)∫P_t dt に合う．
#[test]
fn conservation_throttle_recirc_closed() {
    let mut s = System::build(parts(Some(closing()), true, true)).unwrap();
    let a = s.totals();
    let mut n = 0;
    while s.time() < 0.12 {
        s.step(CYCLE_T / 8.0).unwrap();
        n += 1;
    }
    let b = s.totals();
    let (ws, wt) = (s.shaft_work(), s.turbine_work());
    let r = s.recirc_state().unwrap();
    println!("保存（スロットルと再循環弁）：軸の仕事 {ws:.4} J，∫P_t dt {wt:.4} J，再循環弁 {r:?}，ステップ {}", s.steps());
    assert!(r.2 > 0, "再循環弁が開いていない");
    let n_ops = s.steps() as f64 * 3.0 * 100.0;
    judge_a("保存（質量）", b[0] - a[0], n_ops, a[0]);
    judge_a("保存（エネルギー）", (b[1] - a[1]) + ws + (1.0 - Shaft::ETA_M) * wt, n_ops, a[1].abs() + wt);
    for k in 2..8 {
        judge_a(&format!("保存（成分 {k}）"), b[k] - a[k], n_ops, a[0]);
    }
    let _ = n;
}

/// 設定の誤り（S-25 のテストの 5．利用者の指摘）．
#[test]
fn k115_throttle_recirc_config_errors() {
    let ok = |f: &dyn Fn(&mut SystemParts)| {
        let mut p = parts(Some(closing()), true, false);
        f(&mut p);
        System::build(p).is_ok()
    };
    assert!(ok(&|_| {}));
    assert!(!ok(&|p| p.throttle = Some(ThrottleMove { t_th: 0.0, ..closing() })));
    assert!(!ok(&|p| p.throttle = Some(ThrottleMove { t_th: f64::NAN, ..closing() })));
    assert!(!ok(&|p| p.throttle = Some(ThrottleMove { psi1: 1.5, ..closing() })));
    assert!(!ok(&|p| p.throttle = Some(ThrottleMove { psi0: -0.1, ..closing() })));
    assert!(!ok(&|p| p.throttle = Some(ThrottleMove { pipe: 3, ..closing() })));
    assert!(!ok(&|p| p.links[0][0] = Link::Fixed(hi4_core::EndConfig::closed())), "容積につないでいない端のスロットルを通した");
    let r = Recirc { valve: 4, up: 2, st: 3, a_max: Recirc::A_MAX, dp_open: Recirc::DP_OPEN, dp_close: Recirc::DP_CLOSE };
    for bad in [Recirc { dp_close: 40e3, ..r }, Recirc { dp_close: 30e3, ..r }, Recirc { dp_close: -1.0, ..r }, Recirc { dp_open: f64::INFINITY, ..r }, Recirc { a_max: 0.0, ..r }, Recirc { a_max: -1e-4, ..r }, Recirc { valve: 9, ..r }, Recirc { up: 9, ..r }] {
        assert!(!ok(&|p| p.recirc = Some(bad)), "設定の誤りを通した：{bad:?}");
    }
}

/// 過給圧の制御の設定を変えた速い系（スロットルは管 0 の左の端．開口の比 `psi`）．
fn pi_parts(psi: f64, f: impl Fn(&mut BoostControl)) -> SystemParts {
    let mut p = parts(None, false, false);
    p.links[0][0] = Link::Volume { index: 2, psi };
    let b = p.boost.as_mut().unwrap();
    b.throttle = Some((0, true));
    f(b);
    p
}

/// K-145（判定 A）：比例のゲインと下限を 0 にすると，ウェイストゲートの面積が，積分だけの制御の値（前の面積に，過給圧と目標の差の分を足して切った値）にビットまで一致する．
#[test]
fn k145_e_b02_e_b03_integral_limit() {
    let mut s = System::build(pi_parts(1.0, |_| {})).unwrap();
    for _ in 0..12 {
        s.step(CYCLE_T).unwrap();
    }
    let c = s.boost_control().unwrap();
    assert_eq!((c.k_p, c.psi_wg), (0.0, 0.0));
    let rec: Vec<_> = s.boost_series().copied().collect();
    let (mut a, mut inside) = (0.0f64, 0);
    for r in &rec {
        a = (a + c.k_wg * c.a_max * (r.p_boost - c.p_target) / c.p_target).clamp(0.0, c.a_max);
        assert_eq!(r.a_wg, a, "K-145：積分だけの制御の値と違う");
        inside += (a > 0.0 && a < c.a_max) as usize;
    }
    assert_eq!(s.boost_integral(), Some(a), "K-145：積分の状態が面積と違う");
    println!("K-145：{} サイクル，面積が端でないサイクル {inside}，最後の面積 {:.3e} m²", rec.len(), a);
    assert!(inside > 0, "K-145：面積が動く運転になっていない");
}

/// K-146（判定 A）：スロットルの開口の比が下限より小さいサイクルは，面積が最大で，積分の状態は前のまま．
/// 面積が端に張り付く運転（比例の項が大きい）でも，積分の状態は 0 と最大の面積の間にある．
#[test]
fn k146_e_b02_e_b03_forced_open_and_bounds() {
    // 絞っている間：開け切り，積分の状態は動かない（初めの面積 0 のまま）
    let mut s = System::build(pi_parts(0.5, |b| {
        b.psi_wg = 1.0;
        b.k_p = 2.0;
    }))
    .unwrap();
    for _ in 0..6 {
        s.step(CYCLE_T).unwrap();
    }
    let c = s.boost_control().unwrap();
    assert!(s.boost_series().all(|r| r.a_wg == c.a_max), "K-146：絞っている間に開け切っていない");
    assert_eq!(s.boost_integral(), Some(0.0), "K-146：絞っている間に積分の状態が動いた");
    // 下限ちょうど（開口の比 1，下限 1）は制御する
    let mut s = System::build(pi_parts(1.0, |b| b.psi_wg = 1.0)).unwrap();
    let mut r = System::build(pi_parts(1.0, |_| {})).unwrap();
    for _ in 0..8 {
        s.step(CYCLE_T).unwrap();
        r.step(CYCLE_T).unwrap();
    }
    assert!(s.boost_series().zip(r.boost_series()).all(|(a, b)| a == b), "K-146：開口の比が下限に等しいときに制御していない");
    // 端に張り付く運転：目標が低く比例の項が大きい（最大に張り付く），目標が届かない高さ（0 に張り付く）
    for (target, kp) in [(105e3, 50.0), (400e3, 50.0)] {
        let mut s = System::build(pi_parts(1.0, |b| {
            b.p_target = target;
            b.k_p = kp;
        }))
        .unwrap();
        let mut seen = vec![];
        for _ in 0..10 {
            s.step(CYCLE_T).unwrap();
            let i = s.boost_integral().unwrap();
            assert!((0.0..=c.a_max).contains(&i), "K-146：積分の状態が 0 と最大の間に無い（{i}）");
            seen.push((s.boost_series().last().unwrap().a_wg, i));
        }
        let (a, i) = *seen.last().unwrap();
        println!("K-146：目標 {:.0} kPa，比例 {kp}：面積 {:.3e}，積分の状態 {:.3e}（最大 {:.3e}）", target / 1e3, a, i, c.a_max);
        assert!(a == 0.0 || a == c.a_max, "K-146：面積が端に張り付く運転になっていない");
    }
}

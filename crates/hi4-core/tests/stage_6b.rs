//! 段階 6b の物理テスト（S-28：排気音と吸気音）．関数の名前は確かめることの番号（K-nn）で始める．

mod common;
use common::*;
use hi4_core::sound::{clip, level, SoundError, SoundSource, SoundTrack};
use hi4_core::thermo::{RealGas, Warm};
use hi4_core::{CamPhase, Combustion, CylinderConfig, CylinderInit, CylinderWall, EndConfig, Engine, Geometry, Injection, Link, PipeConfig, Prim, System, SystemParts, Valve, NY, Y_AIR};
use std::f64::consts::PI;

const P_ATM: f64 = 101_325.0;
const C0: f64 = 347.0;
const EPS_CYC: f64 = 1e-3;

fn src(r: f64) -> SoundSource {
    SoundSource { pipe: 0, left: false, r, on: true }
}

/// 正弦波の質量流量の積算 $M(t) = \bar m t + (\hat m/\omega)(1 - \cos\omega t)$ を，一様でない刻み（$h$ の 0.6〜1.0 倍）で記録した track．
/// `tiny` なら，7 ステップごとに 1 ステップを $10^{-9}$ s と残りに分け，記録の値に交互の乱れ $\pm 10^{-13}$ kg を足す
/// （計算の記録の時間積分の誤差の代わり．誤差の無い式の値では，近い 2 点でも 3 次の補間は暴れない）．
fn sine_track(omega: f64, h: f64, t_end: f64, tiny: bool) -> SoundTrack {
    let (mbar, mhat) = (0.05, 0.01);
    let m = |t: f64| mbar * t + mhat / omega * (1.0 - (omega * t).cos());
    let mut tr = SoundTrack::detached(C0, vec![src(1.0)]).unwrap();
    let (mut t, mut k) = (0.0, 0usize);
    let mut sign = 1.0;
    let mut push = |tr: &mut SoundTrack, t: f64| {
        let d = if tiny { sign * 1e-13 } else { 0.0 };
        sign = -sign;
        tr.push(t, &[m(t) + d]);
    };
    push(&mut tr, t);
    while t < t_end {
        let dt = h * (0.8 + 0.2 * (0.7 * k as f64).sin());
        if tiny && k % 7 == 3 {
            push(&mut tr, t + 1e-9);
        }
        t += dt;
        k += 1;
        push(&mut tr, t);
    }
    tr
}

/// 基本波の当てはめ：$c + a\cos\omega\tau + b\sin\omega\tau$ を最小二乗で．振幅と，$\cos(\omega\tau - \varphi)$ の $\varphi$ を返す．
fn fit(taus: &[f64], p: &[f64], omega: f64) -> (f64, f64) {
    let mut m = [[0.0; 4]; 3];
    for (&t, &v) in taus.iter().zip(p) {
        let f = [1.0, (omega * t).cos(), (omega * t).sin()];
        for r in 0..3 {
            for c in 0..3 {
                m[r][c] += f[r] * f[c];
            }
            m[r][3] += f[r] * v;
        }
    }
    for i in 0..3 {
        let piv = m[i][i];
        for x in m[i].iter_mut().skip(i) {
            *x /= piv;
        }
        for r in 0..3 {
            if r != i {
                let f = m[r][i];
                for c in i..4 {
                    m[r][c] -= f * m[i][c];
                }
            }
        }
    }
    let (a, b) = (m[1][3], m[2][3]);
    ((a * a + b * b).sqrt(), b.atan2(a))
}

/// 1 周期を描いて，振幅の相対の差と位相の差（rad）と，継ぎ目の段差，音圧の最大を返す．
fn sine_errors(omega: f64, fs: f64, tiny: bool) -> (f64, f64, f64, f64) {
    let period = 2.0 * PI / omega;
    let t_a = 0.01;
    let tr = sine_track(omega, 1.0 / fs, t_a + 2.0 * period, tiny);
    let c = tr.render(t_a, period, fs, 1e3).unwrap();
    let n = c.p.len();
    let tau0 = t_a + 1.0 / C0;
    let taus: Vec<f64> = (0..n).map(|i| tau0 + i as f64 * period / n as f64).collect();
    let (amp, phi) = fit(&taus, &c.p, omega);
    let amp_ref = omega * 0.01 / (4.0 * PI * 1.0);
    let phi_ref = omega * 1.0 / C0;
    let dphi = ((phi - phi_ref + PI).rem_euclid(2.0 * PI) - PI).abs();
    ((amp - amp_ref).abs() / amp_ref, dphi, c.seam, c.peak / amp_ref)
}

/// K-130（判定 B）：正弦波の質量流量で，音圧の振幅が $\omega_s\hat m/(4\pi r)$ に，位相の遅れが $\omega_s r/c_0$ に，標本化周波数の列で次数 2 で収束する．
/// 極小の刻みが混ざる記録でも同じ値（山が出ない）．1 周期の標本の数が整数でなくても，継ぎ目に端数の跳びが出ない．
#[test]
fn k130_e_sn01_point_source() {
    let omega = 2.0 * PI * 200.0;
    let r: Vec<_> = [12e3, 24e3, 48e3].iter().map(|&fs| sine_errors(omega, fs, false)).collect();
    for (fs, x) in [12, 24, 48].iter().zip(&r) {
        println!("K-130 {fs} kHz：振幅の差 {:.3e}，位相の差 {:.3e} rad，継ぎ目 {:.3e}", x.0, x.1, x.2);
    }
    judge_b("K-130 振幅", [r[0].0, r[1].0, r[2].0], 2.0, 1e-12);
    judge_b("K-130 位相", [r[0].1, r[1].1, r[2].1], 2.0, 1e-10);
    // 極小の刻みが混ざる記録（S-28 のテストの 1 の 4）
    let t = sine_errors(omega, 48e3, true);
    println!("K-130 極小の刻みあり：振幅の差 {:.3e}，位相の差 {:.3e}，音圧の最大 / 振幅 {:.6}", t.0, t.1, t.3);
    assert!((t.0 - r[2].0).abs() <= 1e-3 && (t.1 - r[2].1).abs() <= 1e-3, "K-130：極小の刻みで値が変わる");
    assert!(t.3 <= 1.01, "K-130：極小の刻みで音圧に山が出る（{}）", t.3);
    // 端数の標本（S-28 のテストの 1 の 5）：48 kHz で 1 周期 2133.33 標本
    let omega2 = 2.0 * PI * 48e3 / (2133.0 + 1.0 / 3.0);
    let f = sine_errors(omega2, 48e3, false);
    println!("K-130 端数の標本（2133.33）：継ぎ目 {:.3e}，整数（200 Hz，240 標本）の継ぎ目 {:.3e}", f.2, r[2].2);
    assert!(f.2 <= 1e-6, "K-130：端数の標本で継ぎ目が跳ぶ（{}）", f.2);
}

/// K-131（判定 C eps_cyc）：管（0.5 m，摩擦あり）の左の端のよどみ圧を 100 Hz で動かし，右の端を大気にした系（両端の開口の比 0.3）で，
/// 6 周期目の再生の波形の継ぎ目の段差が ε_cyc 以下．
/// - 両端を絞り摩擦を入れるのは，管の固有の振動（347 Hz）を減衰させて周期定常にするため（1 次元の開いた端はほぼ完全に反射し，6 周期では消えない）．
/// - 刻みは周期の 1/1000 の格子にそろえる．駆動はステップの中で一定なので，刻みの位置が周期ごとにずれると駆動そのものが周期的でなくなり，
///   2 階の差分がその段差を拾う（そろえないと段差は $10^{-3}$ の大きさで止まった．機関の系は段ごとに連続に駆動するので当たらない）．
#[test]
fn k131_e_sn02_seam() {
    use hi4_core::wall::Friction;
    let g = air();
    let n = 25;
    let mut cfg = PipeConfig::uniform(g, n, 0.5, 0.04);
    cfg.friction = Some(Friction { kf: 1.0, f_re: 16.0 });
    let init = vec![Prim { rho: P_ATM / (g.r * 300.0), u: 0.0, p: P_ATM, y: y_air() }; n];
    let atm = EndConfig { psi: 0.3, p0: P_ATM, t0: 300.0, y0: y_air() };
    let mut s = System::build(SystemParts { pipes: vec![(cfg, init)], links: vec![[Link::Fixed(atm), Link::Fixed(atm)]], ..Default::default() }).unwrap();
    let mut tr = SoundTrack::new(&s, C0, vec![src(1.0)]).unwrap();
    tr.record(&s);
    let (f, period) = (100.0, 0.01);
    let grid = period / 1000.0;
    while s.time() < 6.0 * period + 0.001 {
        let p0 = P_ATM + 2e3 * (2.0 * PI * f * s.time()).sin();
        s.set_fixed(0, true, EndConfig { p0, ..atm }).unwrap();
        let next = ((s.time() / grid).round() + 1.0) * grid;
        s.step_once(next - s.time()).unwrap();
        tr.record(&s);
    }
    let early = tr.render(period, period, 48e3, 20.0).unwrap();
    let last = tr.render(5.0 * period, period, 48e3, 20.0).unwrap();
    println!("K-131：6 周期目の継ぎ目 {:.3e}（2 周期目 {:.3e}．記録），音圧レベル {:?} dB，音圧の最大 {:.3} Pa，切った {}", last.seam, early.seam, last.lp, last.peak, last.clipped);
    assert!(last.seam <= EPS_CYC, "K-131：継ぎ目の段差 {} が ε_cyc を超える", last.seam);
}

fn valve(open_deg: f64, lmax: f64, d: f64) -> Valve {
    Valve { theta_o: open_deg.to_radians(), duration: 240f64.to_radians(), lmax, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) }
}

fn rho_pt(g: &RealGas, p: f64, t: f64, y: &[f64; NY]) -> f64 {
    let mut w = Warm::default();
    let mut rho = p / (g.r_air() * t);
    for _ in 0..60 {
        rho = p / (g.props(t, rho, y, &mut w).unwrap().r * t);
    }
    rho
}

/// 1 気筒（直噴 φ 1）と吸排気の管（S-08 の形）．
fn single() -> System {
    let g = RealGas::default();
    let pipe = |len: f64, n: usize| {
        let mut c = PipeConfig::uniform(air(), n, len, 0.025);
        c.real = Some(g.clone());
        (c, vec![Prim { rho: rho_pt(&g, P_ATM, 300.0, &Y_AIR), u: 0.0, p: P_ATM, y: Y_AIR }; n])
    };
    let cyl = CylinderConfig { name: "気筒".into(), geom: Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }, offset: 0.0, intake: valve(350.0, 0.009, 0.033), exhaust: valve(140.0, 0.009, 0.028), combustion: Some(Combustion::default()), wall: Some(CylinderWall::default()), injection: Some(Injection { phi_target: Some(1.0), ..Default::default() }) };
    let atm = || Link::Fixed(EndConfig { psi: 1.0, p0: P_ATM, t0: 300.0, y0: Y_AIR });
    let mut en = Engine::new(3000.0);
    en.theta0 = PI;
    en.dtheta_max = 1f64.to_radians();
    System::build(SystemParts {
        pipes: vec![pipe(0.3, 7), pipe(0.3, 7)],
        cylinders: vec![(cyl, CylinderInit { p: P_ATM, t: 300.0, y: Y_AIR, burned: None })],
        links: vec![[atm(), Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, atm()]],
        engine: Some(en),
        real: Some(g),
        ..Default::default()
    })
    .unwrap()
}

fn fingerprint(s: &System) -> String {
    format!("{:?} {:?} {:?} {:?} {:?} {:?}", s.totals(), s.cylinder(0).state_now(), s.cylinder(0).last_cycle(), s.pipe(0).prim(3), s.pipe(1).prim(3), s.steps())
}

/// K-132（独立）：音の記録をした計算としない計算で，系の状態とサイクルの記録がビットまで同じ．
#[test]
fn k132_e_sn01_independent() {
    let t_end = 2.0 * 4.0 * PI / (3000.0 * PI / 30.0);
    let (a, b) = std::thread::scope(|sc| {
        let h = sc.spawn(move || {
            let mut s = single();
            while s.time() < t_end - 1e-12 {
                s.step_once(t_end - s.time()).unwrap();
            }
            fingerprint(&s)
        });
        let mut s = single();
        let mut tr = SoundTrack::new(&s, C0, vec![SoundSource { pipe: 1, left: false, r: 1.0, on: true }, SoundSource { pipe: 0, left: true, r: 1.0, on: true }]).unwrap();
        tr.record(&s);
        while s.time() < t_end - 1e-12 {
            s.step_once(t_end - s.time()).unwrap();
            tr.record(&s);
        }
        let period = 4.0 * PI / (3000.0 * PI / 30.0);
        let c = tr.render(period * 0.5, period * 0.5, 48e3, 20.0).unwrap();
        println!("K-132：記録 {} 点，半サイクルの音圧レベル {:?} dB（排気 {:?}，吸気 {:?}），音圧の最大 {:.2} Pa", tr.len(), c.lp, c.lp_each[0], c.lp_each[1], c.peak);
        (h.join().unwrap(), fingerprint(&s))
    });
    assert_eq!(a, b, "K-132：音を記録すると系の計算が変わる");
}

/// E-SN02，E-SN03 の定義どおり（判定 A．S-28 のテストの 4）と，記録の範囲の外（テストの 5），設定の誤り．
#[test]
fn sound_definitions() {
    let p = [0.0, 10.0, -25.0, 20.0, 40.0, -20.0];
    let (s, n) = clip(&p, 20.0);
    assert_eq!(s, vec![0.0f32, 0.5, -1.0, 1.0, 1.0, -1.0]);
    assert_eq!(n, 2, "切った標本の数（±1 ちょうどは切らない）");
    let rms = (p.iter().map(|x| x * x).sum::<f64>() / 6.0).sqrt();
    assert_eq!(level(&p), Some(20.0 * (rms / 20e-6).log10()));
    assert_eq!(level(&[0.0; 8]), None, "実効値 0 で「無い」にならない");
    // 音源を切ると，その音源の分が入らない
    let omega = 2.0 * PI * 200.0;
    let (h, t_end) = (1.0 / 48e3, 0.03);
    let one = sine_track(omega, h, t_end, false);
    let mut two = SoundTrack::detached(C0, vec![src(1.0), SoundSource { pipe: 1, left: true, r: 2.0, on: false }]).unwrap();
    let mut t = 0.0;
    let mut k = 0usize;
    let m = |t: f64| 0.05 * t + 0.01 / omega * (1.0 - (omega * t).cos());
    two.push(t, &[m(t), 3.0 * m(t)]);
    while t < t_end {
        t += h * (0.8 + 0.2 * (0.7 * k as f64).sin());
        k += 1;
        two.push(t, &[m(t), 3.0 * m(t)]);
    }
    let (a, b) = (one.render(0.01, 0.005, 48e3, 20.0).unwrap(), two.render(0.01, 0.005, 48e3, 20.0).unwrap());
    assert_eq!(a.p, b.p, "切った音源の分が入る");
    assert_eq!(b.lp_each[1], None);
    // 記録の範囲の外
    assert!(matches!(one.render(0.0, 0.005, 48e3, 20.0), Err(SoundError::OutOfRange { .. })), "記録の初めより前を求めて誤りにならない");
    assert!(matches!(one.render(t_end - 0.004, 0.005, 48e3, 20.0), Err(SoundError::OutOfRange { .. })), "記録の終わりより後を求めて誤りにならない");
    // 設定の誤り
    assert!(SoundTrack::detached(0.0, vec![]).is_err());
    assert!(SoundTrack::detached(C0, vec![src(0.0)]).is_err());
    assert!(one.render(0.01, 0.0, 48e3, 20.0).is_err() && one.render(0.01, 0.005, 0.0, 20.0).is_err() && one.render(0.01, 0.005, 48e3, -1.0).is_err());
    let s = single();
    assert!(SoundTrack::new(&s, C0, vec![SoundSource { pipe: 0, left: false, r: 1.0, on: true }]).is_err(), "気筒につないだ端を音源にできた");
    assert!(SoundTrack::new(&s, C0, vec![SoundSource { pipe: 5, left: true, r: 1.0, on: true }]).is_err(), "無い管を音源にできた");
    assert!(SoundTrack::new(&s, C0, vec![SoundSource { pipe: 1, left: false, r: 1.0, on: true }]).is_ok());
}


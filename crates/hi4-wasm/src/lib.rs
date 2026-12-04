//! hi4-core を WebAssembly に出す薄い窓口．段階 1 では速さの測定だけを出す（C の呼び出し規約．依存するクレートは無い）．

use hi4_core::thermo::{RealGas, Warm};
use hi4_core::{Gas, Pipe, PipeConfig, Prim, NY, Y_AIR};

/// 管 1 本（セル `n` 個）を `steps` ステップ進め，進んだ時刻を返す（時間は呼び出し側が測る．最適化で計算が消されないように時刻を返す）．
/// `mode`：0 比熱が一定の空気，1 6 成分の空気 300 K，2 既燃ガス 1150 K（排気管），3 既燃ガス 2000 K，4 新気 350 K と既燃ガス 1000 K の境目．
/// 1〜4 に 10 を足すと，CO と NO の反応速度を入れる（段階 1c）．
#[no_mangle]
pub extern "C" fn hi4_bench_pipe_mode(n: u32, steps: u32, mode: u32) -> f64 {
    let mut p = bench_pipe_mode(n as usize, mode);
    run(&mut p, steps)
}

/// 管を `steps` ステップ進め，進んだ時刻を返す（誤りは −1）．
pub fn run(p: &mut Pipe, steps: u32) -> f64 {
    for _ in 0..steps {
        if p.step_once(f64::INFINITY).is_err() {
            return -1.0;
        }
    }
    p.time()
}

/// 段階 1a の測定（比熱が一定の空気）．
#[no_mangle]
pub extern "C" fn hi4_bench_pipe(n: u32, steps: u32) -> f64 {
    hi4_bench_pipe_mode(n, steps, 0)
}

fn burned(g: &RealGas, phi: f64) -> [f64; NY] {
    let af = g.af_st() / phi;
    [0.0, 0.0, af / (1.0 + af), 1.0 / (1.0 + af), 0.0, 0.0]
}

/// 速さの測定の管：長さ 7.5 m，直径 40 mm の閉じた管，中央に圧力の山（mode 0 は段階 1a と同じ密度が一様な空気．ほかは温度が一様）．
pub fn bench_pipe_mode(n: usize, mode: u32) -> Pipe {
    let mut cfg = PipeConfig::uniform(Gas::air(), n, 7.5, 0.04);
    cfg.reactions = mode > 10;
    let mode = mode % 10;
    let g = RealGas::default();
    let (t_l, t_r, y_l, y_r) = match mode {
        1 => (300.0, 300.0, Y_AIR, Y_AIR),
        2 => (1150.0, 1150.0, burned(&g, 1.0), burned(&g, 1.0)),
        3 => (2000.0, 2000.0, burned(&g, 1.0), burned(&g, 1.0)),
        4 => (350.0, 1000.0, Y_AIR, burned(&g, 1.0)),
        _ => (300.0, 300.0, Y_AIR, Y_AIR),
    };
    if mode > 0 {
        cfg.real = Some(g.clone());
    }
    let rho = |p: f64, t: f64, y: &[f64; NY]| -> f64 {
        if mode == 0 {
            // 段階 1a と同じ条件（密度が一様）
            let _ = (p, t, y);
            return 1.2;
        }
        let mut w = Warm::default();
        let mut r = p / (288.0 * t);
        for _ in 0..30 {
            r = p / (g.props(t, r, y, &mut w).map(|q| q.r).unwrap_or(288.0) * t);
        }
        r
    };
    let init: Vec<Prim> = (0..n)
        .map(|i| {
            let x = (i as f64 + 0.5) / n as f64 - 0.5;
            let p = 101_325.0 * (1.0 + 0.5 * (-x * x / 0.005).exp());
            let (t, y) = if x < 0.0 { (t_l, y_l) } else { (t_r, y_r) };
            Prim { rho: rho(p, t, &y), u: 0.0, p, y }
        })
        .collect();
    Pipe::new(cfg, &init).expect("測定の管の設定")
}

/// 段階 2a の測定の系：管 4 本（各 `n` セル，長さ 2 m）と容積 2 つ（各 1 L）．既燃ガス 1150 K，管 0 の中央に圧力の山．
/// 管 0：閉端 → 容積 0，管 1：容積 0 → 容積 1，管 2：容積 0 → 容積 1，管 3：容積 1 → 閉端．
pub fn bench_system(n: usize, reactions: bool) -> hi4_core::System {
    bench_system_with(n, reactions, false)
}

/// `junction` が真なら，容積 0 を向きを扱う合流部に替える（段階 2b の測定）．
pub fn bench_system_with(n: usize, reactions: bool, junction: bool) -> hi4_core::System {
    use hi4_core::{EndConfig, JunctionConfig, Link, VolumeConfig, VolumeInit};
    let g = RealGas::default();
    let y = burned(&g, 1.0);
    let t = 1150.0;
    let mut w = Warm::default();
    let rho_of = |p: f64, w: &mut Warm| -> f64 {
        let mut r = p / (288.0 * t);
        for _ in 0..30 {
            r = p / (g.props(t, r, &y, w).map(|q| q.r).unwrap_or(288.0) * t);
        }
        r
    };
    let mut pipes = vec![];
    for k in 0..4 {
        let mut cfg = PipeConfig::uniform(Gas::air(), n, 2.0, 0.04);
        cfg.real = Some(g.clone());
        cfg.reactions = reactions;
        let init: Vec<Prim> = (0..n)
            .map(|i| {
                let x = (i as f64 + 0.5) / n as f64 - 0.5;
                let p = if k == 0 { 101_325.0 * (1.0 + 0.5 * (-x * x / 0.005).exp()) } else { 101_325.0 };
                Prim { rho: rho_of(p, &mut w), u: 0.0, p, y }
            })
            .collect();
        pipes.push((cfg, init));
    }
    let v = |name: &str| (VolumeConfig { name: name.to_string(), volume: 1e-3, wall: None }, VolumeInit { p: 101_325.0, t, y });
    let c = EndConfig::closed();
    let l = |i: usize| Link::Volume { index: i, psi: 1.0 };
    if junction {
        let jn = |phi: f64| Link::Junction { index: 0, phi };
        let v1 = Link::Volume { index: 0, psi: 1.0 };
        return hi4_core::System::with_junctions(pipes, vec![v("容積 1")], vec![JunctionConfig::new("合流部")], vec![[Link::Fixed(c), jn(std::f64::consts::PI)], [jn(0.5), v1], [jn(-0.5), v1], [v1, Link::Fixed(c)]]).expect("測定の系の設定");
    }
    hi4_core::System::new(pipes, vec![v("容積 0"), v("容積 1")], vec![[Link::Fixed(c), l(0)], [l(0), l(1)], [l(0), l(1)], [l(1), Link::Fixed(c)]]).expect("測定の系の設定")
}

/// 段階 2a の測定：系を `steps` ステップ進め，進んだ時刻を返す（誤りは −1）．
#[no_mangle]
pub extern "C" fn hi4_bench_system(n: u32, steps: u32, reactions: u32) -> f64 {
    // reactions：1 の位は反応，10 の位は合流部
    let mut s = bench_system_with(n as usize, !reactions.is_multiple_of(10), reactions >= 10);
    for _ in 0..steps {
        if s.step_once(f64::INFINITY).is_err() {
            return -1.0;
        }
    }
    s.time()
}

/// 段階 3a の測定の系：気筒 `ncyl` 個（それぞれ吸気の管と排気の管．各 `n` セル，長さ 0.3 m．外側は 1 気圧の容器）．3000 rpm．
/// `fire` は燃焼：0 なし，1 予混合 φ 1，2 直噴（吸気上死点後 80°，3.7e-5 kg）．Woschni の壁の熱，反応あり．6 成分のとき（S-09 の測ること 2，S-11 の測ること 4）．
pub fn bench_engine(ncyl: usize, n: usize, real: bool, fire: u8) -> hi4_core::System {
    use hi4_core::{CamPhase, Combustion, CylinderConfig, CylinderInit, CylinderWall, Engine, EndConfig, Geometry, Injection, Link, SystemParts, Valve};
    let di = fire == 2 && real;
    let fire = fire > 0 && real;
    use std::f64::consts::PI;
    let g = RealGas::default();
    let geom = Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 };
    let valve = |o: f64, d: f64| Valve { theta_o: o.to_radians(), duration: 240f64.to_radians(), lmax: 0.009, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) };
    let (p, t) = (101_325.0, 300.0);
    let y0 = if fire && !di {
        let f = 1.0 / (g.af_st() + 1.0);
        [1.0 - f, f, 0.0, 0.0, 0.0, 0.0]
    } else {
        Y_AIR
    };
    let mut w = Warm::default();
    let mut rho = p / (287.0 * t);
    if real {
        for _ in 0..30 {
            rho = p / (g.props(t, rho, &y0, &mut w).map(|q| q.r).unwrap_or(288.0) * t);
        }
    }
    let atm = EndConfig { psi: 1.0, p0: p, t0: t, y0 };
    let (mut pipes, mut links, mut cyls) = (vec![], vec![], vec![]);
    for k in 0..ncyl {
        let mut c = PipeConfig::uniform(Gas::air(), n, 0.3, 0.04);
        if real {
            c.real = Some(g.clone());
            c.reactions = fire;
        }
        pipes.push((c.clone(), vec![Prim { rho, u: 0.0, p, y: y0 }; n]));
        pipes.push((c, vec![Prim { rho, u: 0.0, p, y: y0 }; n]));
        links.push([Link::Fixed(atm), Link::Cylinder { index: k, intake: true }]);
        links.push([Link::Cylinder { index: k, intake: false }, Link::Fixed(atm)]);
        let cfg = CylinderConfig { name: format!("気筒 {k}"), geom, offset: k as f64 * PI, intake: valve(350.0, 0.033), exhaust: valve(140.0, 0.028), combustion: fire.then(Combustion::default), wall: fire.then(CylinderWall::default), injection: di.then(|| Injection { m_inj: 3.7e-5, ..Default::default() }) };
        // 初めの状態：下死点の 1 気圧，300 K からの等エントロピーの圧縮の値（気筒の位相に合わせる．上死点の近くで冷えすぎないように）
        let r = geom.volume(PI) / geom.volume(PI - k as f64 * PI);
        cyls.push((cfg, CylinderInit { p: p * r.powf(1.35), t: t * r.powf(0.35), y: y0, burned: None }));
    }
    let mut en = Engine::new(3000.0);
    en.theta0 = PI;
    hi4_core::System::build(SystemParts { pipes, cylinders: cyls, links, engine: Some(en), reactions: fire, ..Default::default() }).expect("測定の系")
}

/// 4 気筒の既定の系（S-13 の寸法，6 成分の気体，反応あり，回転数は一定，全負荷）．`turbo` なら過給の系（S-22 の既定）．
pub fn inline4_default(rpm: f64, turbo: bool) -> hi4_core::Inline4 {
    use hi4_core::{CamPhase, Combustion, CylinderConfig, CylinderWall, Dynamics, Dyno, Geometry, IgnitionControl, Inline4, Injection, TurboSetup, Valve};
    let valve = |o: f64, l: f64, d: f64| Valve { theta_o: o.to_radians(), duration: 240f64.to_radians(), lmax: l, d_v: d, n_v: 2, cd: 0.7, phase: CamPhase::Fixed(0.0) };
    let comb = Combustion { control: Some(IgnitionControl::default()), ..Default::default() };
    let c = CylinderConfig { name: "気筒".into(), geom: Geometry { bore: 0.086, stroke: 0.086, rod: 0.1435, cr: 10.0 }, offset: 0.0, intake: valve(350.0, 0.009, 0.033), exhaust: valve(140.0, 0.009, 0.028), combustion: Some(comb), wall: Some(CylinderWall::default()), injection: Some(Injection { phi_target: Some(1.0), ..Default::default() }) };
    let mut e = Inline4::new(c, Y_AIR, Some(RealGas::default()));
    e.rpm = rpm;
    e.reactions = true;
    e.dynamics = Some(Dynamics::new(Dyno::Fixed));
    if turbo {
        e.turbo = Some(TurboSetup::default());
    }
    e
}

/// 4 気筒の既定の系を `cycles` サイクル回し，最後の 2 サイクル（と遅れの違いと差分の幅の余裕）の音源の記録を返す（S-28 の手順 1）．
/// 音源は尾管の出口（距離 `r_ex`）と吸気口（`r_in`）の順．音速は大気の温度の値．返すのは記録，最後のサイクルの初めの時刻，サイクルの長さ．
pub fn sound_track_inline4(rpm: f64, cycles: u32, turbo: bool, r_ex: f64, r_in: f64) -> Result<(hi4_core::sound::SoundTrack, f64, f64), String> {
    use hi4_core::sound::{SoundSource, SoundTrack};
    let e = inline4_default(rpm, turbo);
    let ends = e.sound_ends().ok_or("大気の端が無い")?;
    let mut s = e.build().map_err(|x| format!("{x:?}"))?;
    let c0 = (1.4 * 287.0 * e.t_atm).sqrt();
    let src = |(pipe, left): (usize, bool), r: f64| SoundSource { pipe, left, r, on: true };
    let mut tr = SoundTrack::new(&s, c0, vec![src(ends[0], r_ex), src(ends[1], r_in)]).map_err(|x| format!("{x:?}"))?;
    let period = 4.0 * std::f64::consts::PI / (rpm * std::f64::consts::PI / 30.0);
    let cycles = cycles.max(2);
    for _ in 0..cycles - 2 {
        s.step(period).map_err(|x| format!("{x:?}"))?;
    }
    let margin = (r_ex - r_in).abs() / c0 + 1e-3;
    let t_a = s.time() + period;
    let t_end = t_a + period + margin;
    tr.record(&s);
    while s.time() < t_end - 1e-12 {
        s.step_once(t_end - s.time()).map_err(|x| format!("{x:?}"))?;
        tr.record(&s);
    }
    Ok((tr, t_a, period))
}

/// 1 サイクルの音（S-28 の手順 3〜5）を，4 気筒の既定の系で作る．`flags` の 1 の位で排気，2 の位で吸気を入れる．標本化周波数 48 kHz，フルスケール 20 Pa．
pub fn sound_inline4(rpm: f64, cycles: u32, turbo: bool, r_ex: f64, r_in: f64, flags: u32) -> Result<hi4_core::sound::SoundCycle, String> {
    let (mut tr, t_a, period) = sound_track_inline4(rpm, cycles, turbo, r_ex, r_in)?;
    tr.sources[0].on = flags & 1 != 0;
    tr.sources[1].on = flags & 2 != 0;
    tr.render(t_a, period, 48e3, 20.0).map_err(|x| format!("{x:?}"))
}

/// f32 の列を確保する（呼ぶ側が `hi4_free_f32` で返す）．
#[no_mangle]
pub extern "C" fn hi4_alloc_f32(n: u32) -> *mut f32 {
    let mut v = vec![0.0f32; n as usize];
    let p = v.as_mut_ptr();
    std::mem::forget(v);
    p
}

/// `hi4_alloc_f32` で確保した列を返す．
///
/// # Safety
/// `p` と `n` は `hi4_alloc_f32` が返した組で，まだ返していないこと．
#[no_mangle]
pub unsafe extern "C" fn hi4_free_f32(p: *mut f32, n: u32) {
    if !p.is_null() {
        drop(unsafe { Vec::from_raw_parts(p, n as usize, n as usize) });
    }
}

/// 4 気筒の既定の系の 1 サイクルの再生の波形（S-28 の手順 6）．`out` に最大 `cap` 個の標本（E-SN02．$\pm 1$）を書き，
/// `info` に 7 つの値（実際の標本化周波数 [Hz]，音圧レベル（和，排気，吸気）[dB]，音圧の最大 [Pa]，切った標本の数，継ぎ目の段差）を書く
/// （「無い」音圧レベルは NaN）．返すのは標本の数 $N$（`cap` より大きければ書いたのは `cap` 個）．誤りなら −1．
///
/// # Safety
/// `out` は `cap` 個の f32，`info` は 7 個の f64 を書ける領域．
#[no_mangle]
pub unsafe extern "C" fn hi4_sound_inline4(rpm: f64, cycles: u32, turbo: u32, r_ex: f64, r_in: f64, flags: u32, out: *mut f32, cap: u32, info: *mut f64) -> i32 {
    let Ok(c) = sound_inline4(rpm, cycles, turbo != 0, r_ex, r_in, flags) else { return -1 };
    let n = c.s.len().min(cap as usize);
    let out = unsafe { std::slice::from_raw_parts_mut(out, n) };
    out.copy_from_slice(&c.s[..n]);
    let lp = |x: Option<f64>| x.unwrap_or(f64::NAN);
    let vals = [c.fs, lp(c.lp), lp(c.lp_each[0]), lp(c.lp_each[1]), c.peak, c.clipped as f64, c.seam];
    let info = unsafe { std::slice::from_raw_parts_mut(info, 7) };
    info.copy_from_slice(&vals);
    c.s.len() as i32
}

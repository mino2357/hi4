//! 測ること（S-28 の 1〜3．予測として記録．判定しない．重いので手で走らせる）：4 気筒の排気音と吸気音．`HI4_OUT` に記録と 2 s の WAV を書く．

use std::io::Write;

fn log_line(name: &str, line: &str) {
    println!("{line}");
    if let Ok(dir) = std::env::var("HI4_OUT") {
        if let Ok(mut f) = std::fs::OpenOptions::new().create(true).append(true).open(format!("{dir}/{name}")) {
            let _ = writeln!(f, "{line}");
        }
    }
}

/// 16 bit の WAV（モノラル）．1 サイクルの波形を `secs` 秒ぶん繰り返す．
fn write_wav(path: &str, s: &[f32], fs: f64, secs: f64) {
    let rate = fs.round() as u32;
    let n = (secs * fs) as usize;
    let data: Vec<i16> = (0..n).map(|i| (s[i % s.len()] * 32767.0) as i16).collect();
    let mut f = std::fs::File::create(path).unwrap();
    let len = (data.len() * 2) as u32;
    f.write_all(b"RIFF").unwrap();
    f.write_all(&(36 + len).to_le_bytes()).unwrap();
    f.write_all(b"WAVEfmt ").unwrap();
    f.write_all(&16u32.to_le_bytes()).unwrap();
    f.write_all(&1u16.to_le_bytes()).unwrap();
    f.write_all(&1u16.to_le_bytes()).unwrap();
    f.write_all(&rate.to_le_bytes()).unwrap();
    f.write_all(&(rate * 2).to_le_bytes()).unwrap();
    f.write_all(&2u16.to_le_bytes()).unwrap();
    f.write_all(&16u16.to_le_bytes()).unwrap();
    f.write_all(b"data").unwrap();
    f.write_all(&len.to_le_bytes()).unwrap();
    for x in data {
        f.write_all(&x.to_le_bytes()).unwrap();
    }
}

/// 1 サイクルの中の k 番目の高調波の振幅（実効値の音圧レベル [dB]）．4 気筒の点火の周波数は k = 4（1 サイクルに 4 回点火）．
fn harmonic_db(p: &[f64], k: usize) -> f64 {
    let n = p.len() as f64;
    let (mut a, mut b) = (0.0, 0.0);
    for (i, &x) in p.iter().enumerate() {
        let w = 2.0 * std::f64::consts::PI * k as f64 * i as f64 / n;
        a += x * w.cos();
        b += x * w.sin();
    }
    let amp = 2.0 * (a * a + b * b).sqrt() / n;
    20.0 * (amp / 2f64.sqrt() / 20e-6).log10()
}

#[test]
#[ignore]
fn measure_sound_inline4() {
    let cases = [(3000.0, false), (2000.0, false), (3000.0, true)];
    let res: Vec<_> = std::thread::scope(|sc| {
        let hs: Vec<_> = cases
            .iter()
            .map(|&(rpm, turbo)| {
                sc.spawn(move || {
                    let t0 = std::time::Instant::now();
                    let cycles = 12;
                    let (mut tr, t_a, period) = hi4_wasm::sound_track_inline4(rpm, cycles, turbo, 1.0, 1.0).unwrap();
                    let mut render = |on: [bool; 2]| {
                        tr.sources[0].on = on[0];
                        tr.sources[1].on = on[1];
                        tr.render(t_a, period, 48e3, 20.0).unwrap()
                    };
                    let (all, ex, inn) = (render([true, true]), render([true, false]), render([false, true]));
                    let name = format!("{}{rpm:.0}", if turbo { "turbo" } else { "na" });
                    log_line(
                        "sound.txt",
                        &format!(
                            "{name}（{cycles} サイクル目，{:.0} s）：音圧レベル 和 {:.1} dB，排気 {:.1} dB，吸気 {:.1} dB；点火の周波数（{:.0} Hz）の成分 排気 {:.1} dB，吸気 {:.1} dB；音圧の最大 和 {:.2} Pa，排気 {:.2} Pa，吸気 {:.2} Pa；切った標本 {}（{:.2} %）；継ぎ目 {:.2e}；標本化周波数 {:.3} Hz，{} 標本",
                            t0.elapsed().as_secs_f64(),
                            all.lp.unwrap_or(f64::NAN),
                            all.lp_each[0].unwrap_or(f64::NAN),
                            all.lp_each[1].unwrap_or(f64::NAN),
                            rpm / 30.0,
                            harmonic_db(&ex.p, 4),
                            harmonic_db(&inn.p, 4),
                            all.peak,
                            ex.peak,
                            inn.peak,
                            all.clipped,
                            100.0 * all.clipped as f64 / all.s.len() as f64,
                            all.seam,
                            all.fs,
                            all.s.len()
                        ),
                    );
                    (name, all, ex, inn)
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    if let Ok(dir) = std::env::var("HI4_OUT") {
        // 仕様のフルスケール（20 Pa．切れる）の波形と，聞く用の波形．聞く用は，全部の運転に同じフルスケール（和の音圧の最大のうち
        // いちばん大きいものの 1.05 倍）を使い，切らない（利用者の方針：物理のモデルから出たものだけ．運転ごとに音量をそろえない）
        let pfs = 1.05 * res.iter().map(|r| r.1.peak).fold(1e-9, f64::max);
        log_line("sound.txt", &format!("聞く用の WAV のフルスケール（全部の運転に共通）：{pfs:.2} Pa"));
        for (name, all, ex, inn) in &res {
            for (tag, c) in [("all", all), ("ex", ex), ("in", inn)] {
                write_wav(&format!("{dir}/{name}_{tag}.wav"), &c.s, c.fs, 2.0);
                let (s, _) = hi4_core::sound::clip(&c.p, pfs);
                write_wav(&format!("{dir}/{name}_{tag}_common.wav"), &s, c.fs, 3.0);
            }
        }
    }
}

/// 聞き比べ（利用者の指示．2026-12-05．仕様は変えない．今ある部品だけ）：NA の 4 気筒の排気系を変えた形の音源の記録．
/// `muffler` 1：排気管の先に消音器（容積 5 L の膨張室）と尾管（0.5 m，45 mm）を足し，排気の枝管と排気管に摩擦と壁の熱（壁温 500 K 一定）を入れる．
/// `muffler` 2：2 段（容積 5 L → 管 0.6 m → 容積 12 L → 尾管 0.6 m．管は 45 mm）．0 は無し．
/// `unequal`：排気の枝管の長さを 0.36，0.44，0.40，0.42 m にする（既定は 4 本とも 0.40 m）．
fn na_build(mut e: hi4_core::Inline4, muffler: u8, unequal: bool) -> (hi4_core::System, hi4_core::sound::SoundTrack) {
    use hi4_core::sound::{SoundSource, SoundTrack};
    use hi4_core::wall::{Friction, Heat};
    use hi4_core::{EndConfig, Gas, Link, PipeConfig, System, VolumeConfig, VolumeInit, Y_AIR};
    if unequal {
        for (b, l) in e.exhaust_branches.iter_mut().zip([0.36, 0.44, 0.40, 0.42]) {
            b.length = l;
        }
    }
    let mut parts = e.na_parts().unwrap();
    let mut ex = (9usize, false);
    if muffler > 0 {
        // 管 5〜8（排気の枝管）と 9（排気管）
        for (c, _) in parts.pipes.iter_mut().take(10).skip(5) {
            c.friction = Some(Friction { kf: 1.0, f_re: 16.0 });
            c.heat = Some(Heat { kh: 1.0, tw: 500.0 });
        }
        let atm = Link::Fixed(EndConfig { psi: 1.0, p0: e.p_atm, t0: e.t_atm, y0: Y_AIR });
        let (real, reactions, w) = (parts.pipes[9].0.real.clone(), parts.pipes[9].0.reactions, parts.pipes[9].1[0]);
        let add_vol = |parts: &mut hi4_core::SystemParts, name: &str, v: f64| {
            parts.volumes.push((VolumeConfig { name: name.into(), volume: v, wall: None }, VolumeInit { p: e.p_atm, t: e.t_atm, y: Y_AIR }));
            parts.volumes.len() - 1
        };
        let add_pipe = |parts: &mut hi4_core::SystemParts, len: f64, links: [Link; 2]| {
            let n = (len / 0.02).round() as usize;
            let mut c = PipeConfig::uniform(Gas::air(), n, len, 0.045);
            c.real = real.clone();
            c.reactions = reactions;
            parts.pipes.push((c, vec![w; n]));
            parts.links.push(links);
            parts.pipes.len() - 1
        };
        let v1 = add_vol(&mut parts, "消音器 1", 5.0e-3);
        parts.links[9][1] = Link::Volume { index: v1, psi: 1.0 };
        let tail = if muffler == 1 {
            add_pipe(&mut parts, 0.5, [Link::Volume { index: v1, psi: 1.0 }, atm])
        } else {
            let v2 = add_vol(&mut parts, "消音器 2", 12.0e-3);
            add_pipe(&mut parts, 0.6, [Link::Volume { index: v1, psi: 1.0 }, Link::Volume { index: v2, psi: 1.0 }]);
            add_pipe(&mut parts, 0.6, [Link::Volume { index: v2, psi: 1.0 }, atm])
        };
        ex = (tail, false);
    }
    let s = System::build(parts).unwrap();
    let c0 = (1.4 * 287.0 * e.t_atm).sqrt();
    let tr = SoundTrack::new(&s, c0, vec![SoundSource { pipe: ex.0, left: ex.1, r: 1.0, on: true }, SoundSource { pipe: 0, left: true, r: 1.0, on: true }]).unwrap();
    (s, tr)
}

fn na_variant(rpm: f64, cycles: u32, muffler: u8, unequal: bool) -> (hi4_core::sound::SoundTrack, f64, f64) {
    let (mut s, mut tr) = na_build(hi4_wasm::inline4_default(rpm, false), muffler, unequal);
    let period = 4.0 * std::f64::consts::PI / (rpm * std::f64::consts::PI / 30.0);
    for _ in 0..cycles - 2 {
        s.step(period).unwrap();
    }
    let t_a = s.time() + period;
    let t_end = t_a + period + 1e-3;
    tr.record(&s);
    while s.time() < t_end - 1e-12 {
        s.step_once(t_end - s.time()).unwrap();
        tr.record(&s);
    }
    (tr, t_a, period)
}

/// 1 サイクルの高調波のエネルギーのうち，点火の周波数の倍音（k が 4 の倍数）でない分の割合と，1 kHz より上の分の割合．
fn spectrum_shares(p: &[f64], period: f64) -> (f64, f64) {
    let n = p.len() as f64;
    let (mut tot, mut off, mut hi) = (0.0, 0.0, 0.0);
    for k in 1..=200usize {
        let (mut a, mut b) = (0.0, 0.0);
        for (i, &x) in p.iter().enumerate() {
            let w = 2.0 * std::f64::consts::PI * k as f64 * i as f64 / n;
            a += x * w.cos();
            b += x * w.sin();
        }
        let e = a * a + b * b;
        tot += e;
        if k % 4 != 0 {
            off += e;
        }
        if k as f64 / period > 1000.0 {
            hi += e;
        }
    }
    (off / tot, hi / tot)
}

#[test]
#[ignore]
fn measure_sound_variants() {
    let cases = [("a_base", 0u8, false), ("b_muffler", 1, false), ("c_unequal", 0, true), ("d_muffler_unequal", 1, true)];
    let res: Vec<_> = std::thread::scope(|sc| {
        let hs: Vec<_> = cases
            .iter()
            .map(|&(name, muffler, unequal)| {
                sc.spawn(move || {
                    let t0 = std::time::Instant::now();
                    let rpm = 3000.0;
                    let (mut tr, t_a, period) = na_variant(rpm, 14, muffler, unequal);
                    let mut render = |on: [bool; 2]| {
                        tr.sources[0].on = on[0];
                        tr.sources[1].on = on[1];
                        tr.render(t_a, period, 48e3, 20.0).unwrap()
                    };
                    let (all, ex, inn) = (render([true, true]), render([true, false]), render([false, true]));
                    let (off, hi) = spectrum_shares(&ex.p, period);
                    log_line(
                        "variants.txt",
                        &format!(
                            "{name}（14 サイクル目，{:.0} s）：音圧レベル 和 {:.1} dB，排気 {:.1} dB，吸気 {:.1} dB；排気の成分 25 Hz {:.1} dB，50 Hz {:.1} dB，75 Hz {:.1} dB，100 Hz {:.1} dB；排気のエネルギーのうち 100 Hz の倍音でない分 {:.4}，1 kHz より上 {:.4}；音圧の最大 和 {:.2} Pa，排気 {:.2} Pa，吸気 {:.2} Pa；継ぎ目 {:.2e}",
                            t0.elapsed().as_secs_f64(),
                            all.lp.unwrap_or(f64::NAN),
                            all.lp_each[0].unwrap_or(f64::NAN),
                            all.lp_each[1].unwrap_or(f64::NAN),
                            harmonic_db(&ex.p, 1),
                            harmonic_db(&ex.p, 2),
                            harmonic_db(&ex.p, 3),
                            harmonic_db(&ex.p, 4),
                            off,
                            hi,
                            all.peak,
                            ex.peak,
                            inn.peak,
                            all.seam
                        ),
                    );
                    (name, all, ex)
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    if let Ok(dir) = std::env::var("HI4_OUT") {
        // 聞く用（利用者の方針：物理のモデルから出たものだけ．形ごとに音量をそろえない）：4 つの形の全部に同じフルスケール
        // （和の音圧の最大のうち，いちばん大きいものの 1.05 倍）を使い，切らない．大きさの違いも計算のまま
        let pfs = 1.05 * res.iter().map(|r| r.1.peak).fold(1e-9, f64::max);
        log_line("variants.txt", &format!("聞く用の WAV のフルスケール（4 つの形に共通）：{pfs:.2} Pa"));
        for (name, all, ex) in &res {
            for (tag, c) in [("all", all), ("ex", ex)] {
                let (s, _) = hi4_core::sound::clip(&c.p, pfs);
                write_wav(&format!("{dir}/{name}_{tag}.wav"), &s, c.fs, 4.0);
                // 1 サイクルの音圧 [Pa] の列（後から調べられるように）
                let txt: String = c.p.iter().map(|x| format!("{x:.6e}\n")).collect();
                std::fs::write(format!("{dir}/{name}_{tag}.txt"), txt).unwrap();
            }
        }
    }
}

/// 1 サイクルの高調波（基本 1/period）の帯ごとのエネルギーの割合（80 Hz 未満，80〜150，150〜500，500〜1000，1000 Hz 以上）と，
/// いちばん大きい成分から 6 つ（周波数 [Hz]，音圧レベル [dB]）．
fn bands(p: &[f64], period: f64) -> ([f64; 5], Vec<(f64, f64)>) {
    let n = p.len() as f64;
    let mut e = [0.0; 5];
    let mut comps = vec![];
    for k in 1..=(4000.0 * period) as usize {
        let (mut a, mut b) = (0.0, 0.0);
        for (i, &x) in p.iter().enumerate() {
            let w = 2.0 * std::f64::consts::PI * k as f64 * i as f64 / n;
            a += x * w.cos();
            b += x * w.sin();
        }
        let amp = 2.0 * (a * a + b * b).sqrt() / n;
        let f = k as f64 / period;
        let i = if f < 80.0 { 0 } else if f < 150.0 { 1 } else if f < 500.0 { 2 } else if f < 1000.0 { 3 } else { 4 };
        e[i] += amp * amp;
        comps.push((f, 20.0 * (amp / 2f64.sqrt() / 20e-6).max(1e-30).log10()));
    }
    let tot: f64 = e.iter().sum();
    comps.sort_by(|x, y| y.1.partial_cmp(&x.1).unwrap());
    comps.truncate(6);
    (e.map(|x| x / tot), comps)
}

/// 重低音の出方（利用者の問い．2026-12-05．今ある部品だけ．加工なし）：回転数と排気系の形ごとの，排気の音の帯ごとのエネルギー．
#[test]
#[ignore]
fn measure_sound_bass() {
    // （名前，回転数，消音器 0/1/2，不等長）
    let cases = [
        ("a3000", 3000.0, 0u8, false),
        ("b3000", 3000.0, 1, false),
        ("c3000", 3000.0, 0, true),
        ("d3000", 3000.0, 1, true),
        ("e3000_two_stage", 3000.0, 2, true),
        ("a1500", 1500.0, 0, false),
        ("e1500_two_stage", 1500.0, 2, true),
    ];
    let res: Vec<_> = std::thread::scope(|sc| {
        let hs: Vec<_> = cases
            .iter()
            .map(|&(name, rpm, muffler, unequal)| {
                sc.spawn(move || {
                    let t0 = std::time::Instant::now();
                    let (mut tr, t_a, period) = na_variant(rpm, 14, muffler, unequal);
                    let all = tr.render(t_a, period, 48e3, 20.0).unwrap();
                    tr.sources[1].on = false;
                    let ex = tr.render(t_a, period, 48e3, 20.0).unwrap();
                    let (e, top) = bands(&ex.p, period);
                    log_line(
                        "bass.txt",
                        &format!(
                            "{name}（{:.0} s）：和 {:.1} dB，吸気 {:.1} dB，排気 {:.1} dB，音圧の最大 {:.1} Pa，継ぎ目 {:.1e}；エネルギーの割合 80 Hz 未満 {:.4}，80〜150 Hz {:.4}，150〜500 Hz {:.4}，500〜1000 Hz {:.4}，1 kHz 以上 {:.4}；大きい成分 {}",
                            t0.elapsed().as_secs_f64(),
                            all.lp.unwrap_or(f64::NAN),
                            all.lp_each[1].unwrap_or(f64::NAN),
                            ex.lp.unwrap_or(f64::NAN),
                            ex.peak,
                            ex.seam,
                            e[0],
                            e[1],
                            e[2],
                            e[3],
                            e[4],
                            top.iter().map(|(f, l)| format!("{f:.0} Hz {l:.1} dB")).collect::<Vec<_>>().join("，")
                        ),
                    );
                    (name, all)
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    if let Ok(dir) = std::env::var("HI4_OUT") {
        let pfs = 1.05 * res.iter().map(|r| r.1.peak).fold(1e-9, f64::max);
        log_line("bass.txt", &format!("聞く用の WAV のフルスケール（全部の形に共通）：{pfs:.2} Pa"));
        // 聞く用は，聞く位置の音圧そのもの（排気と吸気の和）
        for (name, all) in &res {
            let (s, _) = hi4_core::sound::clip(&all.p, pfs);
            write_wav(&format!("{dir}/{name}_all.wav"), &s, all.fs, 4.0);
        }
    }
}

/// 回転数が上がっていく運転の音（利用者の問い：何が足りないのか．2026-12-05．今ある部品と式だけ．乱数も加工も無し）．
/// 全開のまま，回転数を保つ制御で 1500 rpm に落ち着かせた後，負荷のトルクを 0 にして加速させる（慣性モーメント 1.2 kg·m²．車の分の代わり）．
/// 聞く位置の音圧（排気と吸気の和）を，繰り返さずにそのまま 48 kHz で書く．
#[test]
#[ignore]
fn measure_sound_sweep() {
    use hi4_core::{Dynamics, Dyno};
    let cases = [("sweep_a_straight", 0u8), ("sweep_b_muffler", 1)];
    let res: Vec<_> = std::thread::scope(|sc| {
        let hs: Vec<_> = cases
            .iter()
            .map(|&(name, muffler)| {
                sc.spawn(move || {
                    let t0 = std::time::Instant::now();
                    let mut e = hi4_wasm::inline4_default(1500.0, false);
                    e.dynamics = Some(Dynamics { inertia: 1.2, ..Dynamics::new(Dyno::speed(1500.0)) });
                    let (mut s, mut tr) = na_build(e, muffler, false);
                    // 1500 rpm で 8 サイクル（0.64 s）落ち着かせる
                    let t_hold = 8.0 * 0.08;
                    s.step(t_hold).unwrap();
                    s.set_dyno(Dyno::Torque(0.0));
                    let t_a = s.time();
                    tr.record(&s);
                    let mut next = t_a;
                    while s.time() < t_a + 3.2 && s.omega() * 30.0 / std::f64::consts::PI < 6200.0 {
                        s.step_once(f64::INFINITY).unwrap();
                        tr.record(&s);
                        if s.time() >= next {
                            log_line("sweep.txt", &format!("{name}（{:.0} s）：t {:.2} s，{:.0} rpm", t0.elapsed().as_secs_f64(), s.time() - t_a, s.omega() * 30.0 / std::f64::consts::PI));
                            next += 0.25;
                        }
                    }
                    let span = s.time() - t_a - 0.01;
                    let n = (span * 48e3) as usize;
                    let p = tr.render_span(t_a + 1.0 / tr.c0 + 2.0 / 48e3, n, 48e3).unwrap();
                    (name, p, s.omega() * 30.0 / std::f64::consts::PI)
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    if let Ok(dir) = std::env::var("HI4_OUT") {
        let pfs = 1.05 * res.iter().flat_map(|r| r.1.iter()).fold(1e-9f64, |a, &x| a.max(x.abs()));
        for (name, p, rpm_end) in &res {
            let peak = p.iter().fold(0.0f64, |a, &x| a.max(x.abs()));
            log_line("sweep.txt", &format!("{name}：{:.2} s，終わりの回転数 {rpm_end:.0} rpm，音圧の最大 {peak:.1} Pa，共通のフルスケール {pfs:.1} Pa", p.len() as f64 / 48e3));
            let (s, _) = hi4_core::sound::clip(p, pfs);
            write_wav(&format!("{dir}/{name}.wav"), &s, 48e3, p.len() as f64 / 48e3);
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// アイドルから吹かした過渡の音（利用者の指示．2026-12-05）：今ある部品と式だけ．乱数も加工も無し．
// 形：1 今の形，2 実車に近い排気系＋地面の反射，3 それに出口の音の放射（P-69 の試作），4 それに細かい格子（10 mm），5 過給の系．
// ---------------------------------------------------------------------------------------------------------------------

/// 実車に近い排気系を，右の端が大気の管 `tail` の先に足す（今ある部品だけ）：
/// 触媒（入口と出口の容積 0.4 L ずつ，担体 0.1 m．前面の径 105 mm，開口率 0.76，水力直径 1.1 mm，壁温 700 K）→ 管 0.5 m → 消音器 5 L → 管 1.2 m → 消音器 12 L → 尾管 0.5 m（管は 45 mm）．
/// `hot` の管（排気の枝管，排気管など）と足した管に，摩擦と壁の熱（壁温 500 K 一定）を入れる．返すのは，新しい尾管の番号．
fn add_exhaust_line(parts: &mut hi4_core::SystemParts, tail: usize, hot: &[usize], dx: f64, atm: hi4_core::EndConfig) -> usize {
    use hi4_core::wall::{Friction, Heat};
    use hi4_core::{Gas, Link, PipeConfig, VolumeConfig, VolumeInit, Y_AIR};
    let wall = |c: &mut PipeConfig| {
        c.friction = Some(Friction { kf: 1.0, f_re: 16.0 });
        c.heat = Some(Heat { kh: 1.0, tw: 500.0 });
    };
    for &k in hot {
        wall(&mut parts.pipes[k].0);
    }
    let (real, reactions, w) = (parts.pipes[tail].0.real.clone(), parts.pipes[tail].0.reactions, parts.pipes[tail].1[0]);
    let add_vol = |parts: &mut hi4_core::SystemParts, name: &str, v: f64| {
        parts.volumes.push((VolumeConfig { name: name.into(), volume: v, wall: None }, VolumeInit { p: atm.p0, t: atm.t0, y: Y_AIR }));
        parts.volumes.len() - 1
    };
    let vol = |i: usize| Link::Volume { index: i, psi: 1.0 };
    let add_pipe = |parts: &mut hi4_core::SystemParts, len: f64, links: [Link; 2]| {
        let n = ((len / dx).round() as usize).max(3);
        let mut c = PipeConfig::uniform(Gas::air(), n, len, 0.045);
        c.real = real.clone();
        c.reactions = reactions;
        wall(&mut c);
        parts.pipes.push((c, vec![w; n]));
        parts.links.push(links);
        parts.pipes.len() - 1
    };
    let (v_in, v_out) = (add_vol(parts, "触媒の入口", 0.4e-3), add_vol(parts, "触媒の出口", 0.4e-3));
    parts.links[tail][1] = vol(v_in);
    // 担体（S-07 の形．壁温は一定）
    let a_front = 0.25 * std::f64::consts::PI * 0.105 * 0.105;
    let n = ((0.1 / dx).round() as usize).max(3);
    let mut c = PipeConfig::monolith(Gas::air(), n, 0.1, a_front, 0.76, 1.1e-3);
    c.real = real.clone();
    c.reactions = reactions;
    c.heat = Some(Heat { kh: 1.0, tw: 700.0 });
    parts.pipes.push((c, vec![w; n]));
    parts.links.push([vol(v_in), vol(v_out)]);
    let (m1, m2) = (add_vol(parts, "消音器 1", 5.0e-3), add_vol(parts, "消音器 2", 12.0e-3));
    add_pipe(parts, 0.5, [vol(v_out), vol(m1)]);
    add_pipe(parts, 1.2, [vol(m1), vol(m2)]);
    add_pipe(parts, 0.5, [vol(m2), Link::Fixed(atm)])
}

/// 過渡の音の形：実車に近い排気系と地面の反射，出口の音の放射，格子の幅 [m]，過給の系か．
#[derive(Clone, Copy)]
struct BlipCase {
    name: &'static str,
    line: bool,
    radiation: bool,
    dx: f64,
    turbo: bool,
}

/// 3 つ組の時系列（時刻と 2 つの量）．
type Series3 = Vec<(f64, f64, f64)>;

/// アイドル（900 rpm）から吹かす運転を回して，聞く位置の音圧の列（48 kHz）と，回転数の記録（時刻 [s]，rpm，スロットルの開口の比）を返す．
/// - アイドル：回転数を保つ制御（動力計）で 900 rpm に保ちながら，サイクルごとにスロットルの開口の比を直して，動力計の仕事を 0 に近づける
///   （実機のアイドルの空気量の調整に当たる）．その後，負荷のトルクを 0 にして自由に回す．
/// - 吹かし：0.3 s からスロットルを 0.05 s で全開にし，4500 rpm に達したら（遅くとも 1.2 s で）0.05 s で元の開口の比に戻す．3 s まで．
/// - 聞く位置：尾管の出口の後ろ 2 m，耳の高さ 1.2 m（出口の高さ 0.3 m）．吸気口は出口の 3.5 m 前，高さ 0.6 m．車体の陰は考えない．
///   `line` のときは，地面（剛体）の反射を鏡像の音源として足す．
fn blip(c: BlipCase) -> (Vec<f64>, Series3, Series3) {
    use hi4_core::end::RadiationEnd;
    use hi4_core::sound::{SoundSource, SoundTrack};
    use hi4_core::{Dynamics, Dyno, EndConfig, Inline4, System, TurboSetup, Y_AIR};
    let pi = std::f64::consts::PI;
    let t0 = std::time::Instant::now();
    let rpm_of = |s: &System| s.omega() * 30.0 / pi;
    let mut e = hi4_wasm::inline4_default(900.0, false);
    e.dx = c.dx;
    e.intake_psi = 0.03;
    e.dynamics = Some(Dynamics::new(Dyno::Fixed));
    if c.turbo {
        e.turbo = Some(TurboSetup { recirc: Some((3.0e-4, 30e3, 10e3)), ..TurboSetup::default() });
    }
    let atm = EndConfig { psi: 1.0, p0: e.p_atm, t0: e.t_atm, y0: Y_AIR };
    let mut parts = e.parts().unwrap();
    let (mut tail, intake) = if c.turbo { (Inline4::PIPE_TAIL_TURBO, Inline4::PIPE_AIR) } else { (9, 0) };
    if c.line {
        let hot: Vec<usize> = (5..=tail).collect();
        tail = add_exhaust_line(&mut parts, tail, &hot, c.dx, atm);
    }
    if c.radiation {
        parts.radiation = vec![RadiationEnd::new(tail, false), RadiationEnd::new(intake, true)];
    }
    let mut s = System::build(parts).unwrap();
    let c0 = (1.4 * 287.0 * e.t_atm).sqrt();
    let r = |d: f64, h: f64| (d * d + h * h).sqrt();
    // 直接の音と，地面の鏡像（耳 1.2 m，排気の出口 0.3 m で後ろ 2 m，吸気口 0.6 m で前 5.5 m）
    let mut sources = vec![SoundSource { pipe: tail, left: false, r: r(2.0, 1.2 - 0.3), on: true }, SoundSource { pipe: intake, left: true, r: r(5.5, 1.2 - 0.6), on: true }];
    if c.line {
        sources.push(SoundSource { pipe: tail, left: false, r: r(2.0, 1.2 + 0.3), on: true });
        sources.push(SoundSource { pipe: intake, left: true, r: r(5.5, 1.2 + 0.6), on: true });
    }
    let r_max = sources.iter().map(|x| x.r).fold(0.0, f64::max);
    let mut tr = SoundTrack::new(&s, c0, sources).unwrap();
    let y_in = e.y_intake;
    let set_throttle = |s: &mut System, psi: f64| {
        if c.turbo {
            s.set_link_psi(0, true, psi).unwrap();
        } else {
            s.set_fixed(0, true, EndConfig { psi, p0: e.p_atm, t0: e.t_atm, y0: y_in }).unwrap();
        }
    };
    // アイドルの調整（記録しない）：回転数を 900 rpm に固定して，サイクルごとの軸の仕事（E-A17．図示仕事 − 摩擦）が 0 になる開口の比を探す．
    // 軸の仕事が正（機関が余らせている）なら絞る．サージタンクが満ちるのに数サイクルかかるので，ゆるいゲインで 18 サイクル
    let cyl_log = |s: &System| {
        (0..4)
            .map(|n| match s.cylinder(n).last_cycle() {
                Some(r) => format!("{:.0}{}", r.imep / 1e3, if r.misfire { "×" } else { "" }),
                None => "-".into(),
            })
            .collect::<Vec<_>>()
            .join(" ")
    };
    let mut psi_idle = e.intake_psi;
    let period = 4.0 * pi / (900.0 * pi / 30.0);
    // `HI4_SMOKE` があれば，調整を飛ばして 0.03 s だけ回す（組めて最初の数ステップが走るかの確かめ）
    let smoke = std::env::var("HI4_SMOKE").is_ok();
    for k in 0..if smoke { 0 } else { 18 } {
        let w0 = s.rotation_totals()[4];
        s.step(period).unwrap();
        let dw = s.rotation_totals()[4] - w0;
        psi_idle = (psi_idle * (-0.3 * dw / 60.0).exp().clamp(0.8, 1.25)).clamp(0.008, 0.3);
        set_throttle(&mut s, psi_idle);
        log_line("blip.txt", &format!("{}（{:.0} s）：アイドルの調整 {k}：軸の仕事 {dw:+.1} J，開口の比 {psi_idle:.4}，サージタンク {:.1} kPa，IMEP [{}] kPa", c.name, t0.elapsed().as_secs_f64(), s.volume_state(0).p / 1e3, cyl_log(&s)));
    }
    s.set_dyno(Dyno::Torque(0.0));
    let t_a = s.time();
    tr.record(&s);
    let smooth = |x: f64| {
        let x = x.clamp(0.0, 1.0);
        x * x * (3.0 - 2.0 * x)
    };
    let (t_open, t_ramp, t_end) = if smoke { (0.005, 0.01, 0.03) } else { (0.3, 0.05, 3.0) };
    let mut t_close: Option<f64> = None;
    let mut trace = vec![];
    let mut next = 0.0;
    // 過給の系：過給機の軸の角速度 [rad/s] とコンプレッサの流量 [kg/s] を 0.25 ms ごとに（聞く位置の時刻でなく，系の時刻．t は t_a から）
    let mut tc = vec![];
    let mut next_tc = 0.0;
    while s.time() - t_a < t_end {
        let t = s.time() - t_a;
        if t_close.is_none() && t > t_open && (rpm_of(&s) >= 4500.0 || t >= 1.2) {
            t_close = Some(t);
        }
        let psi = match t_close {
            None => psi_idle + (1.0 - psi_idle) * smooth((t - t_open) / t_ramp),
            Some(tc) => 1.0 + (psi_idle - 1.0) * smooth((t - tc) / t_ramp),
        };
        set_throttle(&mut s, psi);
        if let Err(err) = s.step_once(f64::INFINITY) {
            // 止まったら，そこまでの音を書く（原因を調べるための記録を残す）
            log_line("blip.txt", &format!("{}：t {t:.4} s で止まった：{err:?}．{:.0} rpm，開口の比 {psi:.3}，サージタンク {:.1} kPa，IMEP [{}] kPa", c.name, rpm_of(&s), s.volume_state(0).p / 1e3, cyl_log(&s)));
            break;
        }
        tr.record(&s);
        if c.turbo && t >= next_tc {
            tc.push((s.time() - t_a, s.shaft_state(0).0, s.compressor_state(0).mdot));
            next_tc += 0.25e-3;
        }
        if t >= next {
            trace.push((t, rpm_of(&s), psi));
            if (next * 50.0).round() as i64 % 5 == 0 {
                log_line("blip.txt", &format!("{}（{:.0} s）：t {t:.2} s，{:.0} rpm，開口の比 {psi:.3}，サージタンク {:.1} kPa，IMEP [{}] kPa", c.name, t0.elapsed().as_secs_f64(), rpm_of(&s), s.volume_state(0).p / 1e3, cyl_log(&s)));
            }
            next += 0.02;
        }
    }
    let n = (((s.time() - t_a - 0.02 - (r_max - 2.0) / c0) * 48e3).max(0.0)) as usize;
    let p = tr.render_span(t_a + r_max / c0 + 2.0 / 48e3, n, 48e3).unwrap();
    (p, trace, tc)
}

/// 過渡の音を作って，音圧の列（f64，リトルエンディアン）と回転数の記録を `HI4_OUT` に書く．`HI4_CASES` に形の名前を空白で並べる（無ければ全部）．
/// WAV は，全部の形ができてから，共通の倍率で別に作る（`blip_*.f64` を読む）．
#[test]
#[ignore]
fn measure_sound_blip() {
    let all = [
        BlipCase { name: "blip1_base", line: false, radiation: false, dx: 0.02, turbo: false },
        BlipCase { name: "blip2_line", line: true, radiation: false, dx: 0.02, turbo: false },
        BlipCase { name: "blip3_line_rad", line: true, radiation: true, dx: 0.02, turbo: false },
        BlipCase { name: "blip4_line_rad_fine", line: true, radiation: true, dx: 0.01, turbo: false },
        BlipCase { name: "blip5_turbo_line_rad", line: true, radiation: true, dx: 0.02, turbo: true },
    ];
    let pick = std::env::var("HI4_CASES").unwrap_or_default();
    let cases: Vec<BlipCase> = all.iter().copied().filter(|c| pick.is_empty() || pick.split_whitespace().any(|n| n == c.name)).collect();
    let dir = std::env::var("HI4_OUT").expect("HI4_OUT");
    std::thread::scope(|sc| {
        for c in cases {
            let dir = dir.clone();
            sc.spawn(move || {
                let (p, trace, tc) = blip(c);
                if !tc.is_empty() {
                    let txt: String = tc.iter().map(|(t, w, m)| format!("{t:.6} {w:.4} {m:.6e}\n")).collect();
                    std::fs::write(format!("{dir}/{}_tc.txt", c.name), txt).unwrap();
                }
                let bytes: Vec<u8> = p.iter().flat_map(|x| x.to_le_bytes()).collect();
                std::fs::write(format!("{dir}/{}.f64", c.name), bytes).unwrap();
                let txt: String = trace.iter().map(|(t, r, psi)| format!("{t:.3} {r:.1} {psi:.4}\n")).collect();
                std::fs::write(format!("{dir}/{}_rpm.txt", c.name), txt).unwrap();
                let peak = p.iter().fold(0.0f64, |a, &x| a.max(x.abs()));
                log_line("blip.txt", &format!("{}：できた．{:.2} s，音圧の最大 {peak:.2} Pa", c.name, p.len() as f64 / 48e3));
            });
        }
    });
}

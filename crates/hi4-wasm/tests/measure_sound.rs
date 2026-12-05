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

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
    std::thread::scope(|sc| {
        for (rpm, turbo) in cases {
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
                if let Ok(dir) = std::env::var("HI4_OUT") {
                    for (tag, c) in [("all", &all), ("ex", &ex), ("in", &inn)] {
                        write_wav(&format!("{dir}/{name}_{tag}.wav"), &c.s, c.fs, 2.0);
                    }
                    // 聞く用：和の音圧の最大の 1.05 倍をフルスケールにした（切らない）波形．排気と吸気は和と同じ倍率（大きさの比を保つ）
                    let pfs = 1.05 * all.peak.max(1e-9);
                    for (tag, c) in [("all", &all), ("ex", &ex), ("in", &inn)] {
                        let (s, _) = hi4_core::sound::clip(&c.p, pfs);
                        write_wav(&format!("{dir}/{name}_{tag}_norm.wav"), &s, c.fs, 3.0);
                    }
                }
            });
        }
    });
}

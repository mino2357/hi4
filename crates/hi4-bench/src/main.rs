//! 速さの測定（S-01，S-03 の「測ること」）：管 1 本，セル 750 個．
//! 使い方：hi4-bench [セルの数 750] [ステップの数 10000] [mode 0〜4．省くと全部]
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let n: usize = a.get(1).and_then(|s| s.parse().ok()).unwrap_or(750);
    let steps: u32 = a.get(2).and_then(|s| s.parse().ok()).unwrap_or(10_000);
    let modes: Vec<u32> = match a.get(3).and_then(|s| s.parse().ok()) {
        Some(m) => vec![m],
        None => vec![0, 1, 2, 3, 4, 11, 12, 13, 14],
    };
    let names = ["比熱が一定の空気", "6 成分の空気 300 K", "既燃ガス 1150 K", "既燃ガス 2000 K", "新気と既燃ガスの境目"];
    for m in modes {
        let st = if m == 0 { steps } else { steps / 5 };
        let name = if m > 10 { format!("{}，反応あり", names[(m % 10) as usize]) } else { names[m as usize].to_string() };
        let _ = hi4_wasm::hi4_bench_pipe_mode(n as u32, 20, m);
        let mut p = hi4_wasm::bench_pipe_mode(n, m);
        if let Some(g) = &p.config().real {
            g.take_counts();
        }
        let t0 = Instant::now();
        let t = hi4_wasm::run(&mut p, st);
        let s = t0.elapsed().as_secs_f64();
        if let Some(g) = &p.config().real {
            let c = g.take_counts();
            let cs = n as f64 * st as f64 * 3.0;
            println!(
                "  1 セル 1 段あたり：組成 低温 {:.2}，間 {:.2}，高温 {:.2} 回．拘束した平衡 1 回あたりの Newton {:.2} 回．拘束しない平衡（E-R01）{:.3} 回，1 回あたりの Newton {:.2} 回",
                c.low as f64 / cs,
                c.mid as f64 / cs,
                c.high as f64 / cs,
                (c.newton - c.eq_newton) as f64 / (c.mid + c.high).max(1) as f64,
                c.eq as f64 / cs,
                c.eq_newton as f64 / c.eq.max(1) as f64
            );
        }
        let ns = s * 1e9 / (n as f64 * st as f64 * 3.0);
        println!("native mode={m}（{name}）: cells={n} steps={st} time={s:.3}s sim_t={t:.6e}s ns_per_cell_stage={ns:.1}");
    }
    // 段階 2a：管 4 本（各 200 セル）と容積 2 つ（S-05 の測ること 1）
    if a.get(3).is_none() {
        for code in [0u32, 1, 10, 11] {
            let r = code;
            let n2 = 200;
            let st = steps / 5;
            let _ = hi4_wasm::hi4_bench_system(n2 as u32, 20, r);
            let t0 = Instant::now();
            let t = hi4_wasm::hi4_bench_system(n2 as u32, st, r);
            let s = t0.elapsed().as_secs_f64();
            let ns = s * 1e9 / (4.0 * n2 as f64 * st as f64 * 3.0);
            println!("native 系（管 4 本 × {n2} セル，容積 0 は {}，既燃ガス 1150 K，反応 {}）: steps={st} time={s:.3}s sim_t={t:.6e}s ns_per_pipe_cell_stage={ns:.1}", if r >= 10 { "合流部" } else { "容積" }, !r.is_multiple_of(10));
        }
    }
    // 段階 3a：気筒と吸排気の管（S-08 の測ること 1）
    if a.get(3).is_none() {
        for (ncyl, real, fire) in [(1usize, true, 0u8), (4, true, 0), (4, false, 0), (1, true, 1), (4, true, 1), (4, true, 2)] {
            let n = 20;
            let mut s = hi4_wasm::bench_engine(ncyl, n, real, fire);
            let _ = s.step(if fire > 0 { 0.08 } else { 0.01 });
            let t0 = Instant::now();
            let st0 = s.steps();
            s.step(0.04).expect("測定");
            let sec = t0.elapsed().as_secs_f64();
            let steps = (s.steps() - st0) as f64;
            let cells = (2 * ncyl * n) as f64;
            println!("native 気筒 {ncyl}（管 {} 本 × {n} セル，6 成分 {real}，燃焼 {}，3000 rpm，1 サイクル）: steps={steps} time={sec:.3}s ns_per_pipe_cell_stage={:.1}（気筒を含む全体を管のセルの数で割った値）", 2 * ncyl, ["なし", "予混合", "直噴"][fire as usize], sec * 1e9 / (cells * steps * 3.0));
        }
    }
}

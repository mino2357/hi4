//! 速さの測定（S-01 の「測ること」）：管 1 本，セル 750 個，1 万ステップ．
use std::time::Instant;

fn main() {
    let n: usize = std::env::args().nth(1).and_then(|s| s.parse().ok()).unwrap_or(750);
    let steps: u32 = std::env::args().nth(2).and_then(|s| s.parse().ok()).unwrap_or(10_000);
    let _ = hi4_wasm::hi4_bench_pipe(n as u32, 200); // 温める
    let t0 = Instant::now();
    let t = hi4_wasm::hi4_bench_pipe(n as u32, steps);
    let s = t0.elapsed().as_secs_f64();
    let ns = s * 1e9 / (n as f64 * steps as f64 * 3.0);
    println!("native: cells={n} steps={steps} time={s:.3}s sim_t={t:.6e}s ns_per_cell_stage={ns:.1}");
}

//! hi4-core を WebAssembly に出す薄い窓口．段階 1a では速さの測定だけを出す（C の呼び出し規約．依存するクレートは無い）．

use hi4_core::{Gas, Pipe, PipeConfig, Prim};

/// 管 1 本（セル `n` 個）を `steps` ステップ進め，セル 1 つ・段 1 つあたりの時間 [ns] を返す．時間は呼び出し側が測るので，ここでは計算だけをする．戻り値は最後の時刻（最適化で計算が消されないように）．
#[no_mangle]
pub extern "C" fn hi4_bench_pipe(n: u32, steps: u32) -> f64 {
    let mut p = bench_pipe(n as usize);
    for _ in 0..steps {
        if p.step_once(f64::INFINITY).is_err() {
            return -1.0;
        }
    }
    p.time()
}

/// 速さの測定の管：長さ 7.5 m，直径 40 mm の閉じた管，中央に圧力の山（コマンドラインの測定と同じ条件）．
pub fn bench_pipe(n: usize) -> Pipe {
    let cfg = PipeConfig::uniform(Gas::air(), n, 7.5, 0.04);
    let init: Vec<Prim> = (0..n)
        .map(|i| {
            let x = (i as f64 + 0.5) / n as f64 - 0.5;
            Prim { rho: 1.2, u: 0.0, p: 101_325.0 * (1.0 + 0.5 * (-x * x / 0.005).exp()), y: [1.0, 0.0, 0.0, 0.0] }
        })
        .collect();
    Pipe::new(cfg, &init).expect("測定の管の設定")
}

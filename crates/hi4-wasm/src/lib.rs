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

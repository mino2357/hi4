//! 4 気筒 1 サイクルの計算の時間の内訳（標準の設定．S-31）．
//! 使い方：profile [na|turbo] [回転数 3000] [測る前に回すサイクル 3] [測るサイクル 1] [触媒 1|0]
//! ほかの計算を止めて，1 本だけで走らせる（熱と周波数の制限で時間が伸びるため）．
use hi4_core::{probe, Inline4};
use std::cell::RefCell;
use std::time::Instant;

/// 今の区間，入った時刻（CPU のカウンタ），区間ごとのカウンタの差の和と入った回数
struct Acc {
    id: u8,
    t: u64,
    ticks: [u64; probe::N],
    count: [u64; probe::N],
}

thread_local! {
    static ACC: RefCell<Acc> = const { RefCell::new(Acc { id: probe::OUTSIDE, t: 0, ticks: [0; probe::N], count: [0; probe::N] }) };
}

/// CPU のカウンタ（`Instant` は，この環境では 1 回の読み出しが遅く，区間の切り替えが多い所の時間を水増しする）．
fn ticks() -> u64 {
    #[cfg(target_arch = "x86_64")]
    {
        // SAFETY：rdtsc は副作用の無い命令
        unsafe { core::arch::x86_64::_rdtsc() }
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        use std::sync::OnceLock;
        static T0: OnceLock<Instant> = OnceLock::new();
        T0.get_or_init(Instant::now).elapsed().as_nanos() as u64
    }
}

fn hook(id: u8) {
    ACC.with(|a| {
        let mut a = a.borrow_mut();
        let now = ticks();
        if a.t != 0 {
            let k = a.id as usize;
            a.ticks[k] += now.wrapping_sub(a.t);
        }
        a.id = id;
        a.t = now;
        a.count[id as usize] += 1;
    });
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let turbo = a.get(1).is_some_and(|s| s == "turbo");
    let rpm: f64 = a.get(2).and_then(|s| s.parse().ok()).unwrap_or(3000.0);
    let warm: usize = a.get(3).and_then(|s| s.parse().ok()).unwrap_or(3);
    let cycles: usize = a.get(4).and_then(|s| s.parse().ok()).unwrap_or(1);
    let cat = a.get(5).is_none_or(|s| s != "0");
    let mut e = if turbo { Inline4::standard_turbo() } else { Inline4::standard_na() };
    e.rpm = rpm;
    if !cat {
        e.catalyst = None;
    }
    let mut s = e.build().expect("標準の設定");
    // 試作：環境変数 HI4_THREADS で，管を並べて進めるスレッドの数
    if let Some(n) = std::env::var("HI4_THREADS").ok().and_then(|v| v.parse().ok()) {
        s.set_threads(n);
    }
    let period = 4.0 * std::f64::consts::PI / (rpm * std::f64::consts::PI / 30.0);
    let cells: usize = (0..s.n_pipes()).map(|i| s.pipe(i).n()).sum();
    let t0 = Instant::now();
    s.step(warm as f64 * period).expect("計算");
    let t_warm = t0.elapsed().as_secs_f64();
    probe::set(hook);
    ACC.with(|a| *a.borrow_mut() = Acc { id: probe::OUTSIDE, t: 0, ticks: [0; probe::N], count: [0; probe::N] });
    let (n0, t1, c1) = (s.steps(), Instant::now(), ticks());
    s.step(cycles as f64 * period).expect("計算");
    let total = t1.elapsed().as_secs_f64();
    let per_tick = total / ticks().wrapping_sub(c1) as f64;
    let steps = (s.steps() - n0) as f64;
    println!("標準の設定（{}，{rpm:.0} rpm，触媒 {cat}）：管 {} 本，セル {cells} 個．測る前の {warm} サイクル {:.1} s（計測なし．1 サイクル {:.2} s）", if turbo { "過給" } else { "NA" }, s.n_pipes(), t_warm, t_warm / warm.max(1) as f64);
    println!("測った {cycles} サイクル：{total:.2} s（1 サイクル {:.2} s），{:.0} ステップ／サイクル，1 ステップ {:.1} µs，1 セル 1 段 {:.0} ns", total / cycles as f64, steps / cycles as f64, total / steps * 1e6, total / (steps * 3.0 * cells as f64) * 1e9);
    ACC.with(|a| {
        let a = a.borrow();
        let sum: u64 = a.ticks.iter().sum();
        let mut order: Vec<usize> = (0..probe::N).collect();
        order.sort_by(|&x, &y| a.ticks[y].cmp(&a.ticks[x]));
        for k in order {
            if a.count[k] > 0 {
                println!("  {:5.1} %  {:7.3} s  {:9} 回  {}", 100.0 * a.ticks[k] as f64 / sum as f64, a.ticks[k] as f64 * per_tick / cycles as f64, a.count[k] / cycles as u64, probe::NAMES[k]);
            }
        }
    });
    // 組成の計算の回数（管の気体の設定ごとの数え）
    let mut c = [0u64; 6];
    for i in 0..s.n_pipes() {
        if let Some(g) = &s.pipe(i).config().real {
            let k = g.take_counts();
            for (x, y) in c.iter_mut().zip([k.low, k.mid, k.high, k.newton, k.eq, k.eq_newton]) {
                *x += y;
            }
        }
    }
    let cs = steps * 3.0 * cells as f64;
    println!("  組成の計算（1 セル 1 段あたり）：低温 {:.2}，間 {:.2}，高温 {:.2} 回，Newton {:.2} 回，拘束しない平衡 {:.3} 回（Newton {:.2} 回）", c[0] as f64 / cs, c[1] as f64 / cs, c[2] as f64 / cs, c[3] as f64 / cs, c[4] as f64 / cs, c[5] as f64 / cs);
    // 合流部と管端の反復の回数（作ってからの和）
    let js = s.junction_state(0).2;
    println!("  合流部：解いた回数 {}，外側の反復 平均 {:.1}（最大 {}），内側の反復 平均 {:.1}（1 回の解あたり）", js.solves, js.outer as f64 / js.solves.max(1) as f64, js.max_outer, js.inner as f64 / js.solves.max(1) as f64);
    let (mut es, mut ei) = (0u64, 0u64);
    for i in 0..s.n_pipes() {
        let e = s.pipe(i).end_stats();
        es += e.solves;
        ei += e.iters;
    }
    println!("  管端：解いた回数 {es}，反復 平均 {:.1}", ei as f64 / es.max(1) as f64);
    // 結果の指紋（全部の量の和のビット．高速化の前後で比べる）
    println!("  指紋：{}", s.totals().iter().map(|x| format!("{:016x}", x.to_bits())).collect::<Vec<_>>().join(" "));
    // 管ごとのセルの数と，刻みを決めている管（最後のステップの CFL の刻みが最小の管）
    let mut v: Vec<(usize, usize, f64)> = (0..s.n_pipes()).map(|i| (i, s.pipe(i).n(), s.pipe(i).last_dt())).collect();
    v.sort_by(|x, y| x.2.total_cmp(&y.2));
    println!("  刻みの小さい管（番号，セル，最後の刻み [µs]）：{}", v.iter().take(4).map(|(i, n, d)| format!("{i}・{n}・{:.1}", d * 1e6)).collect::<Vec<_>>().join("，"));
}

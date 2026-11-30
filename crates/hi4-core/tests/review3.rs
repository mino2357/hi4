//! 外部のレビュー 3（2026-11-30）で直した所のテスト．関数の名前は確かめることの番号（K-nn）か保存の検査で始める．

mod common;
use common::*;
use hi4_core::end::{self, EndFail};
use hi4_core::{EndConfig, Error, Heat, JunctionConfig, Link, Pipe, PipeConfig, Prim, System, SystemError, VolumeConfig, VolumeInit, VolumeWall, WallMass};
use std::f64::consts::PI;

const P_ATM: f64 = 101_325.0;
const T_ATM: f64 = 300.0;

fn rest(n: usize, p: f64, t: f64) -> Vec<Prim> {
    vec![Prim { rho: p / (287.0 * t), u: 0.0, p, y: y_air() }; n]
}

/// 系の全部の状態（比べるため）．
fn snapshot(s: &System) -> Vec<u64> {
    let mut v = vec![];
    for k in 0..s.n_pipes() {
        let p = s.pipe(k);
        for i in 0..p.n() {
            let w = p.prim(i);
            v.extend([w.rho.to_bits(), w.u.to_bits(), w.p.to_bits()]);
        }
        v.push(p.time().to_bits());
        v.extend(p.totals().iter().map(|x| x.to_bits()));
    }
    for k in 0..s.n_volumes() {
        v.extend(s.volume_totals(k).iter().map(|x| x.to_bits()));
    }
    let (pj, hj, _) = s.junction_state(0);
    v.extend([pj.to_bits(), hj.to_bits(), s.volume_heat().to_bits(), s.time().to_bits(), s.produced()[0].to_bits(), s.steps()]);
    v
}

/// 保存の前提（P1-6-3）：系が途中の段で止まったとき，管，容積，合流部，積算がステップの前の状態に戻る．
/// 壁の熱を極端に大きくした容積で，段の途中で温度の逆算を失敗させる．
#[test]
fn conservation_rollback_after_failure() {
    let n = 30;
    let wall = VolumeWall { h: 1e8, area: 1.0, tw: 50.0 };
    let mut s = System::with_junctions(
        vec![(closed(n, 0.5), rest(n, 1.5 * P_ATM, 500.0)), (closed(n, 0.5), rest(n, P_ATM, T_ATM)), (closed(n, 0.5), rest(n, P_ATM, T_ATM))],
        vec![(VolumeConfig { name: "冷やす容積".into(), volume: 2e-3, wall: Some(wall) }, VolumeInit { p: P_ATM, t: T_ATM, y: y_air() })],
        vec![JunctionConfig::new("合流部")],
        vec![
            [Link::Fixed(EndConfig::closed()), Link::Junction { index: 0, phi: PI }],
            [Link::Junction { index: 0, phi: PI / 3.0 }, Link::Fixed(EndConfig::closed())],
            [Link::Junction { index: 0, phi: -PI / 3.0 }, Link::Volume { index: 0, psi: 1.0 }],
        ],
    )
    .unwrap();
    let before = snapshot(&s);
    let r = s.step_once(f64::INFINITY);
    assert!(matches!(r, Err(SystemError::Volume { .. })), "止まるはずの段が止まらない：{r:?}");
    let after = snapshot(&s);
    assert_eq!(before.len(), after.len());
    let diff: Vec<usize> = (0..before.len()).filter(|&i| before[i] != after[i]).collect();
    assert!(diff.is_empty(), "止めた後に，ステップの前と違う値がある（{} 個．最初の位置 {:?}）", diff.len(), &diff[..diff.len().min(5)]);
    // 止めた系は，そのあとも同じ誤りを返す
    assert!(s.step_once(f64::INFINITY).is_err());
}

/// 保存（P0-2-2）：流れの無い合流部（全部の枝が同じ静止した状態）で，流れが生まれず，誤りも出ない（出る流量の和が 0 で縮めない）．
#[test]
fn conservation_junction_at_rest() {
    let n = 20;
    let mut s = System::with_junctions(
        (0..3).map(|_| (closed(n, 0.5), rest(n, P_ATM, T_ATM))).collect(),
        vec![],
        vec![JunctionConfig::new("合流部")],
        vec![
            [Link::Fixed(EndConfig::closed()), Link::Junction { index: 0, phi: 0.0 }],
            [Link::Junction { index: 0, phi: 2.0 * PI / 3.0 }, Link::Fixed(EndConfig::closed())],
            [Link::Junction { index: 0, phi: -2.0 * PI / 3.0 }, Link::Fixed(EndConfig::closed())],
        ],
    )
    .unwrap();
    for _ in 0..200 {
        s.step_once(f64::INFINITY).expect("静止した合流部で止まった");
    }
    let mut umax = 0.0_f64;
    for k in 0..3 {
        for i in 0..n {
            umax = umax.max(s.pipe(k).prim(i).u.abs());
        }
    }
    let a = (1.4 * 287.0 * T_ATM).sqrt();
    println!("静止した合流部：流速の最大 {umax:.3e} m/s");
    judge_a("静止した合流部の流速", umax, 200.0 * 3.0 * 100.0, a);
}

/// K-35（P0-3-1）：管端の方程式に有限でない値が入ったら，区間の端を解にして進まずに誤りを返す．
#[test]
fn k35_e_e02_end_invalid_input() {
    let g = air();
    let c = Prim { rho: 1.2, u: 0.0, p: P_ATM, y: y_air() };
    let e = EndConfig { psi: 0.5, p0: f64::NAN, t0: T_ATM, y0: y_air() };
    assert_eq!(end::solve_ideal(&g, &c, &e, P_ATM).err(), Some(EndFail::Invalid));
    let c2 = Prim { p: f64::NAN, ..c };
    let e2 = EndConfig { p0: P_ATM, ..e };
    assert_eq!(end::solve_ideal(&g, &c2, &e2, P_ATM).err(), Some(EndFail::Invalid));
    assert!(end::solve_ideal(&g, &c, &e2, P_ATM).is_ok());
}

/// K-56（P1-5）：担体の管（D_h = 1 mm，セルの幅 10 mm，1000 K，50 kPa）の摩擦の源の項の硬さ（減衰の速さ × 刻み）に余裕がある．
/// D_h を 0.02 mm にすると硬すぎて，値を丸めて続けずに誤り（`Error::Stiff`）で止まる．
#[test]
fn k56_e_f03_monolith_stiffness() {
    let run = |d_h: f64| -> Result<f64, Error> {
        let n = 10;
        let mut cfg = PipeConfig::monolith(air(), n, 0.1, 0.01, 0.8, d_h);
        cfg.left = EndConfig { psi: 1.0, p0: 0.55e5, t0: 1000.0, y0: y_air() };
        cfg.right = EndConfig { psi: 1.0, p0: 0.5e5, t0: 1000.0, y0: y_air() };
        let mut p = Pipe::new(cfg, &rest(n, 0.5e5, 1000.0))?;
        p.step(0.01)?;
        Ok(p.stiffness().0)
    };
    let s = run(1e-3).expect("D_h = 1 mm で止まった");
    println!("担体（D_h 1 mm）：摩擦の減衰の速さ × 刻み の最大 {s:.4}");
    assert!(s < 0.1, "余裕が小さい：{s}");
    match run(2e-5) {
        Err(Error::Stiff { .. }) => {}
        other => panic!("硬すぎる担体で止まらない：{other:?}"),
    }
}

/// K-58（P0-1）：触媒の担体の管に壁の熱容量は付けられない（担体の暖機 E-U02 は範囲の外）．
/// 保存（P1-6-1）：系では double-flux の管を受け付けない．
#[test]
fn k58_e_u01_rejected_settings() {
    let mut cfg = PipeConfig::monolith(air(), 10, 0.1, 0.01, 0.8, 1e-3);
    cfg.heat = Some(Heat { kh: 1.0, tw: 400.0 });
    cfg.wall_mass = Some(WallMass { thickness: 1e-4, rho: 2500.0, c: 900.0, h_e: 10.0, t_amb: 300.0 });
    assert!(matches!(Pipe::new(cfg, &rest(10, P_ATM, T_ATM)), Err(Error::Config(_))));
    let mut c2 = closed(10, 0.5);
    c2.double_flux = true;
    let r = System::new(vec![(c2, rest(10, P_ATM, T_ATM))], vec![], vec![[Link::Fixed(EndConfig::closed()), Link::Fixed(EndConfig::closed())]]);
    assert!(matches!(r, Err(SystemError::Config(_))));
}

//! コンプレッサの map（E-C01〜E-C11 の定常の値）を，回転数と流量の格子で出す（標準の設定のコンプレッサ）．
//! 出力：回転数 [千 rpm]，流量 [kg/s]（基準の状態 298.15 K，101.325 kPa），流量係数，圧力比，効率，出口の温度 [K]
use hi4_core::turbo::{flow_coeff, head_coeff, pressure_ratio, tip_speed, CompressorConfig};
use hi4_core::Gas;
use std::f64::consts::PI;

fn main() {
    let c = CompressorConfig::default();
    let gas = Gas::air();
    let (t01, p01) = (c.t_ref, c.p_ref);
    let rho01 = p01 / (gas.r * t01);
    let cp = gas.gamma * gas.r / (gas.gamma - 1.0);
    println!("n_krpm,mdot_kg_s,phi,pr,eta,t_out_K");
    for n in [60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 180.0, 200.0] {
        let u = tip_speed(c.d_c, n * 1e3 * PI / 30.0);
        for k in 0..=16 {
            let phi = 0.01 * k as f64;
            let mdot = phi * rho01 * 0.25 * PI * c.d_c * c.d_c * u;
            let psi = head_coeff(flow_coeff(mdot, rho01, c.d_c, u), &c);
            let pr = pressure_ratio(psi * 0.5 * u * u, t01, &gas, None).unwrap_or(f64::NAN);
            // 効率（E-C04）と出口の温度（E-C07：翼車の仕事 σ U²）
            let lam = hi4_core::turbo::work_coeff(phi, &c);
            let eta = hi4_core::turbo::efficiency(phi, &c);
            println!("{n:.0},{mdot:.4},{phi:.2},{pr:.3},{eta:.3},{:.1}", t01 + lam * u * u / cp);
        }
    }
}

//! 試作：簡易計算の初めの値（過給機の回転，ウェイストゲートの面積）を，補正の有無で出す．
use hi4_core::Inline4;
use std::f64::consts::PI;

fn main() {
    for rpm in [2000.0, 3000.0, 4000.0] {
        for (ic, k, ev) in [(false, 1.0, 0.95), (true, 1.0, 1.1), (true, 1.1, 1.1), (true, 1.2, 1.1), (true, 1.1, 1.15)] {
            let mut e = Inline4::standard_turbo();
            e.rpm = rpm;
            let mut t = e.turbo.unwrap();
            t.simple_ic = ic;
            t.k_pulse = k;
            t.eta_v = ev;
            e.turbo = Some(t);
            let r = e.simple_match().unwrap();
            println!("{rpm:.0} rpm，インタークーラの温度 {ic}，係数 {k}，体積効率 {ev}：回転 {:.1} 千 rpm，WGV {:.3}（最大に対して），過給圧 {:.1} kPa，p03 {:.1} kPa，空気 {:.4} kg/s，届く {}", r.omega * 30.0 / PI / 1e3, r.a_wg / t.a_wg_max, r.p_boost / 1e3, r.p03 / 1e3, r.mdot_c, r.reachable);
        }
    }
}

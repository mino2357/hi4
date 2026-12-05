//! S-31 のテストの 3：WASM の窓口が作る系が，標準の設定の関数が作る系と同じ（同じ計算で，結果がビットまで同じ）．

use hi4_core::Inline4;

#[test]
fn conservation_wasm_default_is_standard() {
    for turbo in [false, true] {
        let mut a = hi4_wasm::inline4_default(2500.0, turbo).build().unwrap();
        let mut e = if turbo { Inline4::standard_turbo() } else { Inline4::standard_na() };
        e.rpm = 2500.0;
        let mut b = e.build().unwrap();
        assert_eq!(a.n_pipes(), b.n_pipes());
        let dt = 20f64.to_radians() / (2500.0 * std::f64::consts::PI / 30.0);
        a.step(dt).unwrap();
        b.step(dt).unwrap();
        assert_eq!(a.totals(), b.totals(), "窓口の系と標準の設定の系が違う（過給 {turbo}）");
        assert_eq!(a.steps(), b.steps());
    }
}

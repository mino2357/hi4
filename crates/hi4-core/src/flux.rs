//! 数値流束（E-P11：HLLC．Toro，Spruce，Speares 1994）．

use crate::gas::Gas;
use crate::NY;

/// 面の片側の原始変数．
#[derive(Clone, Copy, Debug, Default)]
pub struct Prim {
    pub rho: f64,
    pub u: f64,
    pub p: f64,
    pub y: [f64; NY],
}

/// 保存量の流束 $(\rho u,\ \rho u^2 + p,\ \rho H u,\ \rho Y_k u)$．
#[derive(Clone, Copy, Debug, Default)]
pub struct Flux {
    pub m: f64,
    pub mom: f64,
    pub e: f64,
    pub y: [f64; NY],
}

#[inline]
fn phys(gas: &Gas, w: &Prim) -> (Flux, f64) {
    let e_tot = gas.energy(w.rho, w.p) + 0.5 * w.u * w.u;
    let m = w.rho * w.u;
    let mut y = [0.0; NY];
    for k in 0..NY {
        y[k] = m * w.y[k];
    }
    (Flux { m, mom: m * w.u + w.p, e: w.u * (w.rho * e_tot + w.p), y }, e_tot)
}

/// E-P11：HLLC の流束．波の速さは Davis の見積もり．
pub fn hllc(gas: &Gas, l: &Prim, r: &Prim) -> Flux {
    let al = gas.sound(l.rho, l.p);
    let ar = gas.sound(r.rho, r.p);
    let sl = (l.u - al).min(r.u - ar);
    let sr = (l.u + al).max(r.u + ar);
    let (fl, el) = phys(gas, l);
    if sl >= 0.0 {
        return fl;
    }
    let (fr, er) = phys(gas, r);
    if sr <= 0.0 {
        return fr;
    }
    let dl = l.rho * (sl - l.u);
    let dr = r.rho * (sr - r.u);
    let ss = (r.p - l.p + l.u * dl - r.u * dr) / (dl - dr);
    let star = |w: &Prim, f: &Flux, s: f64, e: f64| -> Flux {
        let c = w.rho * (s - w.u) / (s - ss);
        let us = [c, c * ss, c * (e + (ss - w.u) * (ss + w.p / (w.rho * (s - w.u))))];
        let u0 = [w.rho, w.rho * w.u, w.rho * e];
        let mut y = [0.0; NY];
        for k in 0..NY {
            y[k] = f.y[k] + s * (c * w.y[k] - w.rho * w.y[k]);
        }
        Flux { m: f.m + s * (us[0] - u0[0]), mom: f.mom + s * (us[1] - u0[1]), e: f.e + s * (us[2] - u0[2]), y }
    };
    if ss >= 0.0 {
        star(l, &fl, sl, el)
    } else {
        star(r, &fr, sr, er)
    }
}

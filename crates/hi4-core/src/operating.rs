//! 運転点の計算，性能の指標，掃引（段階 4c．仕様 S-15）．`docs/model/eq-performance.md` の E-A01〜E-A08，E-A17．

use crate::cylinder::CycleRecord;
use crate::system::{System, SystemError};

/// 運転点：回転数 [rpm] と負荷（この段階では吸気の入口の開口の比 ψ．S-15 の手順 1）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OpPoint {
    pub rpm: f64,
    pub load: f64,
}

/// 運転点の計算の設定（S-15 の手順 4）：周期定常の判定の幅 ε_cyc（既定 1e-3），上限のサイクルの数（既定 40），
/// 排気の温度の制限が合ったとみなす幅 δT_ex [K]（既定 5．S-16 の手順 5，6）．
#[derive(Clone, Copy, Debug)]
pub struct OpOptions {
    pub eps: f64,
    pub max_cycles: usize,
    pub dt_ex: f64,
}

impl Default for OpOptions {
    fn default() -> Self {
        OpOptions { eps: 1e-3, max_cycles: 40, dt_ex: 5.0 }
    }
}

/// 運転点の結果（周期定常の 1 サイクル．S-15 の手順 5）．割る量が正でない指標は `None`（BSFC は軸出力と燃料，正味熱効率は燃料の発熱量．利用者の指摘）．
#[derive(Clone, Debug)]
pub struct OpResult {
    pub point: OpPoint,
    /// 周期定常になったか，回したサイクルの数
    pub converged: bool,
    pub cycles: usize,
    /// 気筒ごと：IMEP [Pa]（E-A01），体積効率（E-A08．大気，サージタンク），点火時期 [rad]，x_b,IVC，最高圧力 [Pa]
    pub imep: Vec<f64>,
    pub eta_v_atm: Vec<f64>,
    pub eta_v_tank: Vec<f64>,
    pub theta_ign: Vec<f64>,
    pub xb_ivc: Vec<f64>,
    pub p_max: Vec<f64>,
    /// 未燃部が 1200 K を超えた気筒があったか
    pub hot_unburned: bool,
    /// 軸の仕事 [J]（E-A17），軸トルク [N·m]（E-A02），BMEP [Pa]（E-A03），軸出力 [W]（E-A04），燃料の質量流量 [kg/s]（E-A05），BSFC [kg/J]（E-A06），正味熱効率（E-A07）
    pub w_brake: f64,
    pub torque: f64,
    pub bmep: f64,
    pub power: f64,
    pub mdot_f: f64,
    pub bsfc: Option<f64>,
    pub eta_th: Option<f64>,
    /// 摩擦平均有効圧 [Pa]（摩擦の仕事 / 全気筒の行程容積）
    pub fmep: f64,
    /// 排気の温度の平均 [K]（E-N01．測っていないか「無い」なら None）と，目標の当量比（制限の設定があるとき．S-16 の手順 7）
    pub t_ex: Option<f64>,
    pub phi_t: Option<f64>,
    /// EGR 率（E-EG01．測っていないか「無い」なら None．S-17 の手順 5）
    pub x_egr: Option<f64>,
}

/// 液体の燃料の低位発熱量 [J/kg]（E-A09 の $H_u$．熱の性質の既定と同じ）．
pub const H_U: f64 = 44.0e6;

/// 最後の 2 サイクルが周期定常か（K-93 の判定を最後の 2 つに当てたもの．IMEP は max(|IMEP|, 101.325 kPa) で割る）．点火時期を制御していれば，
/// 最後の 3 サイクルの点火時期の動きが 2 回続けて `dth` 以内．
fn steady_last(s: &System, opt: &OpOptions) -> bool {
    let eps = opt.eps;
    // 排気の温度の制限（S-16 の手順 6）：φ_t が 2 サイクル続けて動かず，最後のサイクルで温度が上限 + δT_ex 以内か，φ_t が上限か，平均が「無い」
    if let Some(x) = s.exhaust_limit() {
        let r: Vec<_> = s.exhaust_series().collect();
        if r.len() < 3 {
            return false;
        }
        let (z, a, b) = (r[r.len() - 3], r[r.len() - 2], r[r.len() - 1]);
        let still = (b.phi_t - a.phi_t).abs() <= 1e-4 && (a.phi_t - z.phi_t).abs() <= 1e-4;
        let within = b.t_ex.is_none_or(|t| t <= x.t_lim + opt.dt_ex) || b.phi_t >= x.phi_max;
        if !(still && within) {
            return false;
        }
    }
    (0..s.n_cylinders()).all(|n| {
        let c = s.cylinder(n);
        let r: Vec<&CycleRecord> = c.cycle_series().collect();
        if r.len() < 3 {
            return false;
        }
        let (a, b) = (r[r.len() - 2], r[r.len() - 1]);
        let ok = (b.imep - a.imep).abs() <= eps * b.imep.abs().max(101_325.0) && (b.eta_v_atm.is_nan() || (b.eta_v_atm - a.eta_v_atm).abs() <= eps * b.eta_v_atm.abs());
        let ign = match c.cfg.combustion.and_then(|cb| cb.control) {
            Some(ctl) => {
                let z = r[r.len() - 3];
                (b.theta_ign - a.theta_ign).abs() <= ctl.dth && (a.theta_ign - z.theta_ign).abs() <= ctl.dth
            }
            None => true,
        };
        ok && ign
    })
}

/// 系の最後のサイクルの記録から指標を求める（E-A01〜E-A08，E-A17）．軸の仕事は気筒 1 の記録の区間の系の値．
pub fn indicators(s: &System, point: OpPoint, converged: bool, cycles: usize) -> OpResult {
    let n = s.n_cylinders();
    let last: Vec<CycleRecord> = (0..n).map(|k| s.cylinder(k).last_cycle().unwrap_or_default()).collect();
    let r0 = last[0];
    let vd = s.cylinder(0).cfg.geom.vd();
    let w_b = r0.w_brake; // E-A17
    let torque = w_b / (4.0 * std::f64::consts::PI); // E-A02
    let bmep = 4.0 * std::f64::consts::PI * torque / (n as f64 * vd); // E-A03
    let omega = r0.rpm_mean * std::f64::consts::PI / 30.0;
    let t_cyc = 4.0 * std::f64::consts::PI / omega;
    let power = w_b / t_cyc; // E-A04
    let m_f: f64 = last.iter().map(|r| r.m_inj).sum();
    let mdot_f = omega / (4.0 * std::f64::consts::PI) * m_f; // E-A05
    let e_f = m_f * H_U; // E-A09
    let bsfc = (power > 0.0 && mdot_f > 0.0 && power.is_finite()).then(|| mdot_f / power); // E-A06
    let eta_th = (e_f > 0.0 && w_b.is_finite()).then(|| w_b / e_f); // E-A07
    OpResult {
        point,
        converged,
        cycles,
        imep: last.iter().map(|r| r.imep).collect(),
        eta_v_atm: last.iter().map(|r| r.eta_v_atm).collect(),
        eta_v_tank: last.iter().map(|r| r.eta_v_tank).collect(),
        theta_ign: last.iter().map(|r| r.theta_ign).collect(),
        xb_ivc: last.iter().map(|r| r.xb_ivc).collect(),
        p_max: last.iter().map(|r| r.p_max).collect(),
        hot_unburned: (0..n).any(|k| s.cylinder(k).burn_state().hot_unburned),
        w_brake: w_b,
        torque,
        bmep,
        power,
        mdot_f,
        bsfc,
        eta_th,
        fmep: r0.w_friction / (n as f64 * vd),
        t_ex: s.exhaust_series().last().and_then(|r| r.t_ex),
        phi_t: s.phi_target(),
        x_egr: s.egr_series().last().and_then(|r| r.x_egr),
    }
}

/// 運転点を周期定常まで計算する（S-15 の手順 4）．`build` は運転点から系を組む（同じ初めの状態から）．上限のサイクルで止まらなければ `converged` が偽．
pub fn run_point(build: &dyn Fn(&OpPoint) -> Result<System, SystemError>, point: OpPoint, opt: &OpOptions) -> Result<OpResult, SystemError> {
    let mut s = build(&point)?;
    let w = point.rpm * std::f64::consts::PI / 30.0;
    let mut cycles = 0;
    let mut converged = false;
    while cycles < opt.max_cycles {
        s.step(4.0 * std::f64::consts::PI / w)?;
        cycles += 1;
        if steady_last(&s, opt) {
            converged = true;
            break;
        }
    }
    Ok(indicators(&s, point, converged, cycles))
}

/// 掃引（性能曲線とマップ．S-15 の手順 6）：運転点の列と，それまでの結果．`results.len()` が次の点の番号．止めたときは，この 2 つを渡して作り直せば続けられる．
#[derive(Clone, Debug)]
pub struct Sweep {
    pub points: Vec<OpPoint>,
    pub results: Vec<OpResult>,
}

impl Sweep {
    pub fn new(points: Vec<OpPoint>) -> Self {
        Sweep { points, results: vec![] }
    }

    /// 次の 1 点を計算する．全部済んでいれば偽を返す．
    pub fn run_next(&mut self, build: &dyn Fn(&OpPoint) -> Result<System, SystemError>, opt: &OpOptions) -> Result<bool, SystemError> {
        let k = self.results.len();
        let Some(&p) = self.points.get(k) else { return Ok(false) };
        self.results.push(run_point(build, p, opt)?);
        Ok(true)
    }

    /// 残りを全部計算する．
    pub fn run_all(&mut self, build: &dyn Fn(&OpPoint) -> Result<System, SystemError>, opt: &OpOptions) -> Result<(), SystemError> {
        while self.run_next(build, opt)? {}
        Ok(())
    }
}

/// 過給の定常点（S-22 の手順 4 の 2〜4．K-12，K-13）：周期定常に達したサイクル（達しなければ None），R-14 の分類（過給圧の系列から），回したサイクルの数，最後の記録．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BoostPoint {
    pub steady: Option<usize>,
    pub class: Option<crate::cylinder::CycleClass>,
    pub cycles: usize,
    pub last: Option<crate::turbo::BoostRecord>,
}

/// 過給の系を周期定常まで進める（S-22 の手順 4 の 2，3）．1 サイクルずつ進め，軸の角速度とウェイストゲートの面積が K-12 の判定を満たし，
/// 気筒があれば R-18 の判定（`steady_start`）も満たしたサイクルで止める．上限 `cap` までに達しなければ，分類を付けて返す（定常点として扱わない．K-13）．
pub fn run_boost(s: &mut System, cap: usize, eps: f64) -> Result<BoostPoint, SystemError> {
    let bc = s.boost_control().ok_or(SystemError::Config("過給圧の制御が無い"))?;
    let omega_e = s.omega();
    let mut steady = None;
    let mut cycles = 0;
    while cycles < cap {
        s.step(crate::engine::CYCLE / omega_e)?;
        cycles += 1;
        let rec: Vec<_> = s.boost_series().copied().collect();
        let w: Vec<f64> = rec.iter().map(|r| r.omega).collect();
        let a: Vec<f64> = rec.iter().map(|r| r.a_wg).collect();
        // 直近 10 サイクルの記録で判定する（K-12）
        let n = w.len();
        let m = crate::turbo::STEADY_WINDOW;
        let turbo_ok = n >= m && crate::turbo::turbo_steady(&w[n - m..], &a[n - m..], bc.a_max, eps).is_some();
        let cyl_ok = s.n_cylinders() == 0 || {
            let x: Vec<Vec<[f64; 2]>> = (0..s.n_cylinders()).map(|k| s.cylinder(k).cycle_series().map(|r| [r.imep, r.eta_v_atm]).collect()).collect();
            let m = x.iter().map(|v| v.len()).min().unwrap_or(0);
            m >= 2 && crate::system::steady_start(&x.iter().map(|v| v[v.len() - 2..].to_vec()).collect::<Vec<_>>(), eps).is_some()
        };
        if turbo_ok && cyl_ok {
            steady = Some(cycles);
            break;
        }
    }
    let p: Vec<f64> = s.boost_series().map(|r| r.p_boost).collect();
    let class = if steady.is_some() { Some(crate::cylinder::CycleClass::Steady) } else { crate::cylinder::classify(&p[p.len().saturating_sub(8)..], eps) };
    Ok(BoostPoint { steady, class, cycles, last: s.boost_series().last().copied() })
}

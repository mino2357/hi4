//! 4 気筒の標準の系（段階 4a．仕様 S-13）．
//!
//! 吸気：大気 → 吸気管 → サージタンク（容積）→ 気筒ごとのランナ → 吸気弁．
//! 排気：排気弁 → 気筒ごとの枝管 → 向きを扱う合流部 → 排気管 → 大気．

use crate::cylinder::{CylinderConfig, CylinderInit};
use crate::end::EndConfig;
use crate::engine::firing_offsets;
use crate::flux::Prim;
use crate::gas::Gas;
use crate::junction::JunctionConfig;
use crate::pipe::PipeConfig;
use crate::system::{Engine, EtaRef, Link, System, SystemError, SystemParts, VolumeConfig, VolumeInit};
use crate::thermo::{RealGas, Warm};
use crate::{NY, Y_AIR};
use std::f64::consts::PI;

/// 管の長さ [m] と直径 [m]．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Duct {
    pub length: f64,
    pub diameter: f64,
}

/// 外部 EGR の経路（S-17 の手順 1，2．既定の値は推定）：排気管の途中の取り出しの容積から，EGR の管でサージタンクへ戻す．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Egr {
    /// 取り出しの位置（合流部の出口からの長さ [m]．既定 0.2），取り出しの容積 [m³]（既定 0.3 L）
    pub l_take: f64,
    pub v_take: f64,
    /// EGR の管（既定 長さ 0.5 m，直径 20 mm）
    pub pipe: Duct,
    /// 冷却器（壁の熱の倍率 k_h と壁温 [K]．既定 3，360 K．`None` なら断熱）
    pub cooler: Option<(f64, f64)>,
    /// 弁の開口の比 ψ_EGR（EGR の管のサージタンクの側の端．既定 0＝閉じ）
    pub psi: f64,
}

impl Default for Egr {
    fn default() -> Self {
        Egr { l_take: 0.2, v_take: 0.3e-3, pipe: Duct { length: 0.5, diameter: 0.02 }, cooler: Some((3.0, 360.0)), psi: 0.0 }
    }
}

/// 触媒の担体（S-31 の手順 5．既定は S-27 の担体）：置く位置（その管の左の端からの距離 [m]），長さ [m]，前面の径 [m]，水力直径 [m]，セルの数，前後の容積 [m³]，初めの担体の温度 [K]．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Catalyst {
    pub position: f64,
    pub length: f64,
    pub d_front: f64,
    pub d_h: f64,
    pub cells: usize,
    pub v_cone: f64,
    pub t0: f64,
}

impl Catalyst {
    /// 既定の担体を，`position` に置く（長さ 0.1 m，前面の径 105 mm，水力直径 1.1 mm，セル 5 個＝幅 20 mm，前後の容積 0.3 L，初め 900 K）．
    pub fn at(position: f64) -> Self {
        Catalyst { position, length: 0.1, d_front: 0.105, d_h: 1.1e-3, cells: 5, v_cone: 0.3e-3, t0: 900.0 }
    }
    fn valid(&self) -> bool {
        let pos = |x: f64| x > 0.0 && x.is_finite();
        pos(self.position) && pos(self.length) && pos(self.d_front) && pos(self.d_h) && self.cells >= 3 && pos(self.v_cone) && pos(self.t0)
    }
}

/// 4 気筒の系の設定（S-13 の手順 2．既定の寸法は推定．実機に合わせ込まない）．
#[derive(Clone, Debug)]
pub struct Inline4 {
    /// 点火の順序（既定 1–3–4–2）
    pub order: [usize; 4],
    /// 気筒の設定のひな形（名前と位相は順序から付ける）
    pub cylinder: CylinderConfig,
    pub intake_pipe: Duct,
    /// サージタンクの体積 [m³]
    pub surge_volume: f64,
    pub runners: [Duct; 4],
    pub exhaust_branches: [Duct; 4],
    pub exhaust_pipe: Duct,
    /// セルの幅の目安 [m]（管ごとに長さを割り切るセルの数にする）
    pub dx: f64,
    /// 回転数 [rpm]，初めのクランク角 [rad]，1 ステップのクランク角の上限 [rad]（既定 0.5°）
    pub rpm: f64,
    pub theta0: f64,
    pub dtheta_max: f64,
    /// 回転数が自由な運転（S-14．`None` なら回転数を一定に保つ）
    pub dynamics: Option<crate::system::Dynamics>,
    /// 大気の圧力 [Pa]，温度 [K]，吸気の大気の組成（予混合なら燃料の蒸気を含む）
    pub p_atm: f64,
    pub t_atm: f64,
    pub y_intake: [f64; NY],
    /// 6 成分の気体（`None` なら比熱が一定の空気），管と筒内の反応
    pub real: Option<RealGas>,
    pub reactions: bool,
    /// 大気の端を閉じる（保存の検査）
    pub closed_ends: bool,
    /// 吸気の入口（大気につながる吸気管の端）の開口の比 ψ（この段階の負荷．S-15 の手順 1．既定 1）
    pub intake_psi: f64,
    /// 排気の温度の制限（S-16．測る所は排気管の合流部の側の端に置き換える）
    pub exhaust_limit: Option<crate::system::ExhaustLimit>,
    /// 外部 EGR（S-17）．`None` なら経路を置かない
    pub egr: Option<Egr>,
    /// A/F センサ（S-18）：排気管（管 9）の合流部の出口からの距離 [m] と設定．`None` なら置かない
    pub sensor: Option<(f64, crate::sensor::AfSensor)>,
    /// 燃料の制御（S-19）．センサは `sensor` の 0 番
    pub fuel: Option<crate::fuel::FuelControl>,
    /// 過給（S-22）．`None` なら過給の経路を置かない
    pub turbo: Option<TurboSetup>,
    /// スロットルの動き（S-25．過給の系だけ）：動かした後の開口の比，動かし始める時刻 [s]，動かす時間 [s]．動かす前は `intake_psi`
    pub throttle_move: Option<(f64, f64, f64)>,
    /// 損失の内訳を入れる（S-29．既定は切）
    pub losses: bool,
    /// 仕事で見た損失の分解を入れる（S-30．既定は切．`losses` と回転数が一定の運転が要る）
    pub loss_split: bool,
    /// すべての管に摩擦を入れる（S-31．倍率 1，円管．既定は切）
    pub friction: bool,
    /// 排気の枝管，集合管，尾管の壁の熱（S-31．壁温 [K] に固定，倍率 1．既定は無し）
    pub exhaust_wall: Option<f64>,
    /// 触媒の担体（S-31 の手順 5．NA は集合管，過給は尾管に置く．既定は無し）
    pub catalyst: Option<Catalyst>,    /// 管の CFL 数（E-P12．既定 0.5．S-31 の標準の設定は 0.8）
    pub cfl: f64,
    /// 弁の流量係数の式（E-L03．吸気，排気．既定は無し）と，掃気（E-Z15〜E-Z17．既定は無し）．S-08 の手順 10，11
    pub valve_cd: Option<[crate::engine::CdLaw; 2]>,
    pub scavenging: Option<crate::cylinder::Scavenging>,
}

/// 4 気筒の系の過給の設定（S-22 の手順 3，4，6．既定は推定）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TurboSetup {
    pub comp: crate::turbo::CompressorConfig,
    pub turb: crate::turbo::TurbineConfig,
    /// 軸の慣性モーメント [kg·m²] と機械効率
    pub i_tc: f64,
    pub eta_m: f64,
    /// ウェイストゲートの面積の最大 [m²]，過給圧の目標 [Pa]，ゲイン，制御の入／切
    pub a_wg_max: f64,
    pub p_target: f64,
    pub k_wg: f64,
    pub control: bool,
    /// 比例のゲイン $k_p$（既定 0）と，過給圧の制御を働かせるスロットルの開口の比の下限 $\psi_{wg}$（既定 0．E-B02，E-B03）
    pub k_p: f64,
    pub psi_wg: f64,
    /// 簡易計算の機関の側の量（体積効率，タービンの入口の温度 [K]）
    pub eta_v: f64,
    pub t03: f64,
    /// 吸気の入口の管（大気 → コンプレッサの入口の容積）と尾管（タービンの出口の容積 → 大気）
    pub air_pipe: Duct,
    pub tail_pipe: Duct,
    /// 容積 [m³]：コンプレッサの入口と出口，タービンの入口と出口
    pub v_c1: f64,
    pub v_c2: f64,
    pub v_t3: f64,
    pub v_t4: f64,
    /// A/F センサをタービンの下流（尾管）に置く（偽なら上流の排気管）
    pub sensor_downstream: bool,
    /// インタークーラ（S-23）．`None` なら置かない
    pub intercooler: Option<Intercooler>,
    /// twin-scroll（S-24）：気筒 1・4 と気筒 2・3 の排気を分ける．偽なら single-scroll
    pub twin: bool,
    /// 再循環弁（S-25）：最大の面積 [m²]，開く圧力差と閉じる圧力差 [Pa]．`None` なら置かない
    pub recirc: Option<(f64, f64, f64)>,
    /// 1 次元のスクロール（S-26）．`None` なら準定常の形（入口の容積から）
    pub scroll: Option<Scroll>,
}

/// タービンの 1 次元のスクロール（S-26 の手順 7，8．既定は推定）：長さ [m]，入口と出口の断面積 [m²]（その間は線形），セルの数．
/// 壁は 4 気筒の排気管と同じ（摩擦と熱伝達を入れない）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Scroll {
    pub length: f64,
    pub a_in: f64,
    pub a_out: f64,
    pub n: usize,
}

impl Default for Scroll {
    fn default() -> Self {
        Scroll { length: 0.15, a_in: 9.6e-4, a_out: 7.0e-4, n: 8 }
    }
}

impl Scroll {
    /// 設定が正しいか（長さと断面積が正で有限，セルは 3 以上）．
    pub fn valid(&self) -> bool {
        let pos = |x: f64| x > 0.0 && x.is_finite();
        pos(self.length) && pos(self.a_in) && pos(self.a_out) && self.n >= 3
    }
    /// 管の体積 [m³]（断面積が線形なので，長さ × 両端の平均）．
    pub fn volume(&self) -> f64 {
        self.length * 0.5 * (self.a_in + self.a_out)
    }
    /// 管の設定（面の断面積は線形，セルの水力直径は面の平均の断面積の円の径．摩擦と熱伝達なし）．
    pub fn pipe(&self, gas: Gas) -> PipeConfig {
        let n = self.n;
        let mut c = PipeConfig::uniform(gas, n, self.length, 1.0);
        c.area = (0..=n).map(|j| self.a_in + (self.a_out - self.a_in) * j as f64 / n as f64).collect();
        c.diam = (0..n).map(|i| (2.0 * (c.area[i] + c.area[i + 1]) / std::f64::consts::PI).sqrt()).collect();
        c
    }
}

/// インタークーラ（S-23 の手順 1，2，5．既定は推定）：中心部の長さ [m]，開口の断面積 [m²]，水力直径 [m]，壁温 [K]，熱伝達と摩擦の倍率，出口のタンクの容積 [m³]．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Intercooler {
    pub length: f64,
    pub area: f64,
    pub d_h: f64,
    pub tw: f64,
    pub kh: f64,
    pub kf: f64,
    pub v_out: f64,
}

impl Default for Intercooler {
    fn default() -> Self {
        Intercooler { length: 0.3, area: 4.0e-3, d_h: 4.0e-3, tw: 320.0, kh: 1.0, kf: 1.0, v_out: 1.0e-3 }
    }
}

impl Intercooler {
    /// 中心部の管（S-07 の担体と同じ形．$(f\,Re)_{lam}$ = 14.2．壁温は一定．S-23 の手順 1）．
    pub fn core(&self, gas: Gas, dx: f64) -> PipeConfig {
        let n = ((self.length / dx).round() as usize).max(3);
        let mut c = PipeConfig::monolith(gas, n, self.length, self.area, 1.0, self.d_h);
        if let Some(f) = c.friction.as_mut() {
            f.kf = self.kf;
        }
        c.heat = Some(crate::wall::Heat { kh: self.kh, tw: self.tw });
        c
    }
    fn valid(&self) -> bool {
        let pos = |x: f64| x > 0.0 && x.is_finite();
        pos(self.length) && pos(self.area) && pos(self.d_h) && pos(self.tw) && pos(self.v_out) && self.kh >= 0.0 && self.kh.is_finite() && self.kf >= 0.0 && self.kf.is_finite()
    }
}

impl Default for TurboSetup {
    fn default() -> Self {
        TurboSetup {
            comp: Default::default(),
            turb: Default::default(),
            i_tc: crate::turbo::Shaft::I_TC,
            eta_m: crate::turbo::Shaft::ETA_M,
            a_wg_max: crate::turbo::BoostControl::A_MAX,
            p_target: crate::turbo::BoostControl::P_TARGET,
            k_wg: crate::turbo::BoostControl::K_WG,
            k_p: 0.0,
            psi_wg: 0.0,
            control: true,
            eta_v: 0.95,
            t03: 1100.0,
            air_pipe: Duct { length: 0.3, diameter: 0.05 },
            tail_pipe: Duct { length: 1.0, diameter: 0.05 },
            v_c1: 0.5e-3,
            v_c2: 1.0e-3,
            v_t3: 0.5e-3,
            v_t4: 0.5e-3,
            sensor_downstream: false,
            intercooler: None,
            twin: false,
            recirc: None,
            scroll: None,
        }
    }
}

impl Inline4 {
    /// 標準の設定（S-31）の NA：G-05 の寸法，燃焼の定数，点火の制御，高負荷の増量，管の摩擦，排気の壁，触媒の担体．回転数と吸気の開口の比は，返った設定で変える．
    pub fn standard_na() -> Self {
        use crate::{CamPhase, Combustion, CylinderWall, Geometry, IgnitionControl, Injection, Valve};
        // 弁の流量係数（E-L03．S-31 の手順 9 の 6）：吸気 C_d0 0.64，α 0.42．排気 C_d0 0.74，α 0.63
        let valve = |open: f64, d_v: f64, cd: f64| Valve { theta_o: open.to_radians(), duration: 240f64.to_radians(), lmax: 0.009, d_v, n_v: 2, cd, phase: CamPhase::Fixed(0.0) };
        let comb = Combustion { c_b: 9.5, c_d: 1.4, x_k: 0.95, control: Some(IgnitionControl { margin: 0.9, ..Default::default() }), ..Default::default() };
        let c = CylinderConfig {
            name: "気筒".into(),
            geom: Geometry { bore: 0.084, stroke: 0.090, rod: 0.145, cr: 10.0 },
            offset: 0.0,
            intake: valve(350.0, 0.033, 0.64),
            exhaust: valve(140.0, 0.028, 0.74),
            combustion: Some(comb),
            wall: Some(CylinderWall::default()),
            injection: Some(Injection { phi_target: Some(1.0), ..Default::default() }),
        };
        let mut e = Inline4::new(c, Y_AIR, Some(RealGas::default()));
        e.reactions = true;
        // 機関の摩擦の定数（S-31 の手順 9 の 5）
        e.dynamics = Some(crate::system::Dynamics { f0: 25.0e3, f1: 0.005, f2: 10.0e3, ..crate::system::Dynamics::new(crate::system::Dyno::Fixed) });
        e.exhaust_limit = Some(crate::system::ExhaustLimit::new(1.0));
        e.friction = true;
        e.exhaust_wall = Some(900.0);
        e.catalyst = Some(Catalyst::at(0.5));
        e.cfl = 0.8;
        e.valve_cd = Some([crate::engine::CdLaw { alpha: 0.42, ..Default::default() }, crate::engine::CdLaw { alpha: 0.63, ..Default::default() }]);
        e
    }

    /// 標準の設定（S-31）の過給：NA の設定に，過給機（S-22 の既定），インタークーラ，過給圧の制御（比例 2，積分 0.2，下限 0），コンプレッサの定数，ウェイストゲートの最大の面積，簡易計算の排気の温度 1250 K．触媒は尾管．
    pub fn standard_turbo() -> Self {
        let mut e = Self::standard_na();
        // コンプレッサの定数（公開の map を無次元にした値），ウェイストゲートの最大の面積（2 倍），過給圧の制御の下限 0（S-31 の手順 9）
        let comp = crate::turbo::CompressorConfig { sigma: 0.874, k_lambda: 2.41, psi_0: 0.972, h: 0.0092, w: 0.033, ..Default::default() };
        e.turbo = Some(TurboSetup { intercooler: Some(Intercooler::default()), t03: 1250.0, eta_v: 1.10, k_p: 2.0, k_wg: 0.2, psi_wg: 0.0, comp, a_wg_max: 6.0e-4, ..Default::default() });
        e.catalyst = Some(Catalyst::at(0.3));
        e
    }

    /// 既定の寸法の系（S-13 の手順 2）．気筒は `cylinder`（段階 3 と同じ形のひな形を渡す）．
    pub fn new(cylinder: CylinderConfig, y_intake: [f64; NY], real: Option<RealGas>) -> Self {
        let d = |length: f64, diameter: f64| Duct { length, diameter };
        Inline4 {
            order: [1, 3, 4, 2],
            cylinder,
            intake_pipe: d(0.5, 0.06),
            surge_volume: 2.0e-3,
            runners: [d(0.3, 0.04); 4],
            exhaust_branches: [d(0.4, 0.035); 4],
            exhaust_pipe: d(1.0, 0.05),
            dx: 0.02,
            rpm: 3000.0,
            theta0: PI,
            dtheta_max: 0.5f64.to_radians(),
            dynamics: None,
            p_atm: 101_325.0,
            t_atm: 300.0,
            y_intake,
            real,
            reactions: false,
            closed_ends: false,
            intake_psi: 1.0,
            exhaust_limit: None,
            egr: None,
            sensor: None,
            fuel: None,
            turbo: None,
            throttle_move: None,
            losses: false,
            loss_split: false,
            friction: false,
            exhaust_wall: None,
            catalyst: None,
            cfl: 0.5,
            valve_cd: None,
            scavenging: None,
        }
    }

    /// 過給の簡易計算（E-M01〜E-M03．S-22 の手順 4 の 1）．過給が無ければ `None`．
    pub fn simple_match(&self) -> Option<crate::turbo::SimpleResult> {
        let t = self.turbo?;
        let g = self.cylinder.geom;
        let v_d = 4.0 * (g.volume(PI) - g.vc());
        let phi = self.cylinder.injection.and_then(|i| i.phi_target).unwrap_or(1.0);
        let af_st = self.real.as_ref().map_or(14.7, |r| r.af_st());
        let inp = crate::turbo::SimpleInput { comp: t.comp, turb: t.turb, eta_m: t.eta_m, a_wg_max: t.a_wg_max, p01: self.p_atm, t01: self.t_atm, p4: self.p_atm, t03: t.t03, p_target: t.p_target, eta_v: t.eta_v, v_d, rpm: self.rpm, phi, af_st, gas: Gas::air(), t_st: t.intercooler.map(|ic| ic.tw) };
        Some(inp.solve())
    }

    /// 管の長さを `f` 倍にした形（K-94 の速い試験）．
    pub fn scaled(mut self, f: f64) -> Self {
        let s = |d: &mut Duct| d.length *= f;
        s(&mut self.intake_pipe);
        self.runners.iter_mut().for_each(s);
        self.exhaust_branches.iter_mut().for_each(s);
        s(&mut self.exhaust_pipe);
        self
    }

    /// 全部の管に CFL 数を入れる（E-P12．S-31 の手順 8）．
    fn apply_cfl(&self, pipes: &mut [(PipeConfig, Vec<Prim>)]) -> Result<(), SystemError> {
        if !(self.cfl > 0.0 && self.cfl <= 1.0) {
            return Err(SystemError::Config("CFL 数は 0 より大きく 1 以下"));
        }
        for (c, _) in pipes.iter_mut() {
            c.cfl = self.cfl;
        }
        Ok(())
    }

    /// 排気の管（番号の範囲）に壁の熱を入れる（S-31．壁温は一定，倍率 1）．
    fn exhaust_heat(&self, pipes: &mut [(PipeConfig, Vec<Prim>)], range: impl Iterator<Item = usize>) -> Result<(), SystemError> {
        let Some(tw) = self.exhaust_wall else { return Ok(()) };
        if !(tw > 0.0 && tw.is_finite()) {
            return Err(SystemError::Config("排気の管の壁温は正で有限"));
        }
        for i in range {
            pipes[i].0.heat = Some(crate::wall::Heat { kh: 1.0, tw });
        }
        Ok(())
    }

    /// 触媒の担体を，管 `idx` の途中に入れる（S-31 の手順 5）：管 `idx` を位置までに縮め，前の容積，担体の管，後の容積，残りの管を足す（管と容積は最後に足す．番号は変わらない）．
    fn insert_catalyst(&self, pipes: &mut Vec<(PipeConfig, Vec<Prim>)>, volumes: &mut Vec<(VolumeConfig, VolumeInit)>, links: &mut Vec<[Link; 2]>, idx: usize, cat: &Catalyst) -> Result<(), SystemError> {
        let (orig, init) = pipes[idx].clone();
        let (len, d) = (orig.dx.iter().sum::<f64>(), orig.diam[0]);
        let rest = len - cat.position - cat.length;
        if !(cat.valid() && rest > 0.0) {
            return Err(SystemError::Config("触媒の担体：位置と長さは管の中，寸法と容積と温度は正で有限，セルは 3 以上"));
        }
        let part = |length: f64| -> (PipeConfig, Vec<Prim>) {
            let n = ((length / self.dx).round() as usize).max(3);
            let mut c = PipeConfig::uniform(orig.gas, n, length, d);
            c.real = orig.real.clone();
            c.reactions = orig.reactions;
            c.friction = orig.friction;
            c.heat = orig.heat;
            (c, vec![init[0]; n])
        };
        let a_front = 0.25 * PI * cat.d_front * cat.d_front;
        let mm = crate::wall::MonoMass::new(a_front);
        let mut mono = PipeConfig::monolith(orig.gas, cat.cells, cat.length, a_front, mm.ofa, cat.d_h);
        mono.real = orig.real.clone();
        mono.reactions = orig.reactions;
        mono.heat = Some(crate::wall::Heat { kh: 1.0, tw: cat.t0 });
        mono.mono_mass = Some(mm);
        let (v_in, v_out) = (volumes.len(), volumes.len() + 1);
        let vi = VolumeInit { p: init[0].p, t: self.t_atm, y: init[0].y };
        volumes.push((VolumeConfig { name: "触媒の前".into(), volume: cat.v_cone, wall: None }, vi));
        volumes.push((VolumeConfig { name: "触媒の後".into(), volume: cat.v_cone, wall: None }, vi));
        let end = links[idx][1];
        pipes[idx] = part(cat.position);
        links[idx][1] = Link::Volume { index: v_in, psi: 1.0 };
        pipes.push((mono, vec![init[0]; cat.cells]));
        links.push([Link::Volume { index: v_in, psi: 1.0 }, Link::Volume { index: v_out, psi: 1.0 }]);
        pipes.push(part(rest));
        links.push([Link::Volume { index: v_out, psi: 1.0 }, end]);
        Ok(())
    }

    fn density(&self, p: f64, t: f64, y: &[f64; NY]) -> f64 {
        match &self.real {
            None => p / (Gas::air().r * t),
            Some(g) => {
                let mut w = Warm::default();
                let mut rho = p / (g.r_air() * t);
                for _ in 0..50 {
                    match g.props(t, rho, y, &mut w) {
                        Ok(q) => rho = p / (q.r * t),
                        Err(_) => break,
                    }
                }
                rho
            }
        }
    }

    /// EGR の経路があるときの管の番号（S-17）：排気管の下流の側（取り出しの容積から大気）と，EGR の管（弁は右の端）．
    pub const PIPE_TAIL: usize = 10;
    pub const PIPE_EGR: usize = 11;

    /// 系を組む．管の番号：0 吸気管，1〜4 ランナ（気筒 1〜4），5〜8 排気の枝管，9 排気管．容積 0 はサージタンク，合流部 0 は排気の合流部．
    /// EGR の経路があれば，9 は合流部から取り出しの容積（容積 1）まで，10 は取り出しの容積から大気，11 は EGR の管（取り出しの容積からサージタンク）．
    pub fn build(&self) -> Result<System, SystemError> {
        System::build(self.parts()?)
    }

    /// 系の部品の一覧（`build` が組む前の形．NA は `na_parts`，過給は `turbo_parts`）．
    pub fn parts(&self) -> Result<SystemParts, SystemError> {
        if self.turbo.is_some() {
            self.turbo_parts()
        } else {
            self.na_parts()
        }
    }

    /// NA の系の部品の一覧（`build` が組む前の形．管と容積の番号は `build` の説明のとおり）．組む前に部品を足したり替えたりするとき
    /// （測ること：消音器の容積と尾管を足す，管に壁の熱を入れる）に使う．過給の系では誤り．
    pub fn na_parts(&self) -> Result<SystemParts, SystemError> {
        if self.turbo.is_some() {
            return Err(SystemError::Config("na_parts は NA の系だけ"));
        }
        let off = firing_offsets(self.order).ok_or(SystemError::Config("点火の順序は 1〜4 の並べ替え"))?;
        let (p, t) = (self.p_atm, self.t_atm);
        let mk = |duct: &Duct, y: &[f64; NY]| -> (PipeConfig, Vec<Prim>) {
            let n = ((duct.length / self.dx).round() as usize).max(3);
            let mut c = PipeConfig::uniform(Gas::air(), n, duct.length, duct.diameter);
            c.real = self.real.clone();
            c.reactions = self.reactions && self.real.is_some();
            c.friction = self.friction.then_some(crate::wall::Friction { kf: 1.0, f_re: 16.0 });
            let rho = self.density(p, t, y);
            (c, vec![Prim { rho, u: 0.0, p, y: *y }; n])
        };
        let mut pipes = vec![mk(&self.intake_pipe, &self.y_intake)];
        for r in &self.runners {
            pipes.push(mk(r, &self.y_intake));
        }
        for b in &self.exhaust_branches {
            pipes.push(mk(b, &Y_AIR));
        }
        let mut volumes = vec![(VolumeConfig { name: "サージタンク".into(), volume: self.surge_volume, wall: None }, VolumeInit { p, t, y: self.y_intake })];
        match self.egr {
            None => pipes.push(mk(&self.exhaust_pipe, &Y_AIR)),
            Some(e) => {
                if !(e.l_take > 0.0 && e.l_take < self.exhaust_pipe.length && e.v_take > 0.0 && e.psi.is_finite() && (0.0..=1.0).contains(&e.psi)) {
                    return Err(SystemError::Config("EGR：取り出しの位置は排気管の中，容積は正，弁の開口の比は 0〜1"));
                }
                let d = self.exhaust_pipe.diameter;
                pipes.push(mk(&Duct { length: e.l_take, diameter: d }, &Y_AIR));
                pipes.push(mk(&Duct { length: self.exhaust_pipe.length - e.l_take, diameter: d }, &Y_AIR));
                let (mut c, init) = mk(&e.pipe, &Y_AIR);
                if let Some((kh, tw)) = e.cooler {
                    c.heat = Some(crate::wall::Heat { kh, tw });
                }
                pipes.push((c, init));
                volumes.push((VolumeConfig { name: "EGR の取り出し".into(), volume: e.v_take, wall: None }, VolumeInit { p, t, y: Y_AIR }));
            }
        }
        let atm = |y: [f64; NY]| if self.closed_ends { EndConfig::closed() } else { EndConfig { psi: 1.0, p0: p, t0: t, y0: y } };
        let surge = Link::Volume { index: 0, psi: 1.0 };
        let inlet = if self.closed_ends { EndConfig::closed() } else { EndConfig { psi: self.intake_psi, p0: p, t0: t, y0: self.y_intake } };
        let mut links = vec![[Link::Fixed(inlet), surge]];
        for k in 0..4 {
            links.push([surge, Link::Cylinder { index: k, intake: true }]);
        }
        // 合流部の枝の向き：枝管はすべて 0，排気管は π（気筒について対称．S-13 の手順 2 の 2）
        for k in 0..4 {
            links.push([Link::Cylinder { index: k, intake: false }, Link::Junction { index: 0, phi: 0.0 }]);
        }
        match self.egr {
            None => links.push([Link::Junction { index: 0, phi: PI }, Link::Fixed(atm(Y_AIR))]),
            Some(e) => {
                let take = Link::Volume { index: 1, psi: 1.0 };
                links.push([Link::Junction { index: 0, phi: PI }, take]);
                links.push([take, Link::Fixed(atm(Y_AIR))]);
                links.push([take, Link::Volume { index: 0, psi: e.psi }]);
            }
        }
        let geom = self.cylinder.geom;
        let cylinders = (0..4)
            .map(|k| {
                let mut c = self.cylinder.clone();
                c.name = format!("気筒 {}", k + 1);
                c.offset = off[k];
                // 初めの状態：下死点の大気からの等エントロピーの圧縮の値（気筒の位相に合わせる）
                let th_n = self.theta0 - off[k];
                let r = geom.volume(PI) / geom.volume(th_n);
                let r = if r > 1.0 { r } else { 1.0 };
                (c, CylinderInit { p: p * r.powf(1.35), t: t * r.powf(0.35), y: self.y_intake, burned: None })
            })
            .collect();
        let n_ex = pipes.len() - usize::from(self.egr.is_some());
        self.exhaust_heat(&mut pipes, 5..n_ex)?;
        if let Some(cat) = self.catalyst {
            if self.egr.is_some() {
                return Err(SystemError::Config("触媒の担体と外部 EGR は組み合わせない（S-31）"));
            }
            self.insert_catalyst(&mut pipes, &mut volumes, &mut links, 9, &cat)?;
        }
        self.apply_cfl(&mut pipes)?;
        let mut sensors = vec![];
        if let Some((dist, cfg)) = self.sensor {
            let (c, init) = &pipes[9];
            let dx = c.dx[0];
            if !(dist >= 0.0 && dist < dx * init.len() as f64) {
                return Err(SystemError::Config("A/F センサの位置は排気管（管 9）の中"));
            }
            sensors.push(crate::sensor::SensorProbe { pipe: 9, cell: ((dist / dx) as usize).min(init.len() - 1), cfg });
        }
        let mut en = Engine::new(self.rpm);
        en.theta0 = self.theta0;
        en.dtheta_max = self.dtheta_max;
        en.dynamics = self.dynamics;
        Ok(SystemParts {
            pipes,
            volumes,
            junctions: vec![JunctionConfig::new("排気の合流部")],
            cylinders,
            links,
            engine: Some(en),
            real: self.real.clone(),
            reactions: self.reactions,
            eta_ref: Some(EtaRef { rho_atm: self.density(p, t, &Y_AIR), surge: Some(0) }),
            exhaust_limit: self.exhaust_limit.map(|x| crate::system::ExhaustLimit { pipe: 9, left: true, ..x }),
            egr_probe: self.egr.map(|_| crate::system::EgrProbe { pipe: Self::PIPE_EGR, left: false }),
            sensors,
            fuel: self.fuel.clone(),
            losses: self.losses,
            loss_split: self.loss_split,
            valve_cd: self.valve_cd,
            scavenging: self.scavenging,
            ..Default::default()
        })
    }
}

impl Inline4 {
    /// 過給の系の管の番号：0 吸気管（コンプレッサの出口の容積 → サージタンク），1〜4 ランナ，5〜8 排気の枝管，9 排気管（合流部 → タービンの入口の容積），
    /// 10 尾管（タービンの出口の容積 → 大気），11 吸気の入口の管（大気 → コンプレッサの入口の容積）．容積：0 サージタンク，1 コンプレッサの入口，2 コンプレッサの出口，
    /// 3 タービンの入口，4 タービンの出口．弁 0 はウェイストゲート（S-22 の手順 3）．
    pub const PIPE_AIR: usize = 11;
    /// インタークーラの中心部の管の番号（S-23．コンプレッサの出口の容積 → インタークーラの出口のタンク（容積 5））．
    pub const PIPE_IC: usize = 12;

    /// twin-scroll のスクロール 2（気筒 2・3）の排気管の番号と，その入口の容積の番号（S-24）．twin-scroll でなければ None．
    pub fn twin_indices(&self) -> Option<(usize, usize)> {
        let t = self.turbo?;
        t.twin.then(|| if t.intercooler.is_some() { (13, 6) } else { (12, 5) })
    }
    pub const PIPE_TAIL_TURBO: usize = 10;

    /// 音源の管端（S-28 の手順 6）：尾管の出口（管の番号，左の端か）と吸気口．NA の系は排気管の右の端と吸気管の左の端，
    /// 過給の系は尾管（`PIPE_TAIL_TURBO`）の右の端と吸気の入口の管（`PIPE_AIR`）の左の端．大気の端を閉じた系では None．
    pub fn sound_ends(&self) -> Option<[(usize, bool); 2]> {
        if self.closed_ends {
            return None;
        }
        // 触媒の担体があれば，大気の端は最後に足した管の右の端
        let tail = |plain: usize| if self.catalyst.is_some() { self.parts().map(|p| p.pipes.len() - 1).unwrap_or(plain) } else { plain };
        Some(match self.turbo {
            Some(_) => [(tail(Self::PIPE_TAIL_TURBO), false), (Self::PIPE_AIR, true)],
            None => [(tail(if self.egr.is_some() { 10 } else { 9 }), false), (0, true)],
        })
    }

    /// 1 次元のスクロールの管の番号（S-26．管の最後）．無ければ None．
    pub fn scroll_pipe(&self) -> Option<usize> {
        let t = self.turbo?;
        t.scroll.map(|_| 12 + usize::from(t.intercooler.is_some()))
    }

    /// 過給の系の部品の一覧（`build` が組む前の形．管と容積の番号は `PIPE_AIR` の説明のとおり）．NA の系では誤り．
    pub fn turbo_parts(&self) -> Result<SystemParts, SystemError> {
        let Some(tc) = self.turbo else {
            return Err(SystemError::Config("turbo_parts は過給の系だけ"));
        };
        if self.egr.is_some() {
            return Err(SystemError::Config("過給と外部 EGR はこの段階では組み合わせない（S-22）"));
        }
        let pos = |x: f64| x > 0.0 && x.is_finite();
        if !(pos(tc.v_c1) && pos(tc.v_c2) && pos(tc.v_t3) && pos(tc.v_t4) && pos(tc.eta_v) && pos(tc.t03)) {
            return Err(SystemError::Config("過給：容積，体積効率，タービンの入口の温度は正で有限"));
        }
        let sm = self.simple_match().expect("過給の設定");
        let off = firing_offsets(self.order).ok_or(SystemError::Config("点火の順序は 1〜4 の並べ替え"))?;
        let (p, t) = (self.p_atm, self.t_atm);
        let mk = |duct: &Duct, y: &[f64; NY]| -> (PipeConfig, Vec<Prim>) {
            let n = ((duct.length / self.dx).round() as usize).max(3);
            let mut c = PipeConfig::uniform(Gas::air(), n, duct.length, duct.diameter);
            c.real = self.real.clone();
            c.reactions = self.reactions && self.real.is_some();
            c.friction = self.friction.then_some(crate::wall::Friction { kf: 1.0, f_re: 16.0 });
            let rho = self.density(p, t, y);
            (c, vec![Prim { rho, u: 0.0, p, y: *y }; n])
        };
        let mut pipes = vec![mk(&self.intake_pipe, &self.y_intake)];
        for r in &self.runners {
            pipes.push(mk(r, &self.y_intake));
        }
        for b in &self.exhaust_branches {
            pipes.push(mk(b, &Y_AIR));
        }
        pipes.push(mk(&self.exhaust_pipe, &Y_AIR));
        pipes.push(mk(&tc.tail_pipe, &Y_AIR));
        pipes.push(mk(&tc.air_pipe, &self.y_intake));
        if let Some(ic) = tc.intercooler {
            if !ic.valid() {
                return Err(SystemError::Config("インタークーラ：長さ，面積，水力直径，壁温，出口のタンクの容積は正で有限，倍率は 0 以上の有限"));
            }
            let mut c = ic.core(Gas::air(), self.dx);
            c.real = self.real.clone();
            let n = c.dx.len();
            let rho = self.density(p, t, &self.y_intake);
            pipes.push((c, vec![Prim { rho, u: 0.0, p, y: self.y_intake }; n]));
        }
        if tc.twin {
            pipes.push(mk(&self.exhaust_pipe, &Y_AIR)); // スクロール 2 の排気管（S-24 の手順 7 の 1）
        }
        // 1 次元のスクロール（S-26 の手順 7）：入口の容積 → スクロールの管 → タービン．入口の容積をスクロールの体積だけ減らす
        let scroll_pipe = match tc.scroll {
            None => None,
            Some(sc) => {
                if tc.twin || !sc.valid() || sc.volume() >= tc.v_t3 {
                    return Err(SystemError::Config("1 次元のスクロール：single-scroll だけ，長さと断面積は正で有限，セルは 3 以上，体積はタービンの入口の容積より小さい"));
                }
                let mut c = sc.pipe(Gas::air());
                c.real = self.real.clone();
                c.reactions = self.reactions && self.real.is_some();
                let rho = self.density(p, t, &Y_AIR);
                pipes.push((c, vec![Prim { rho, u: 0.0, p, y: Y_AIR }; sc.n]));
                Some(pipes.len() - 1)
            }
        };
        let v = |name: &str, vol: f64, y: [f64; NY]| (VolumeConfig { name: name.into(), volume: vol, wall: None }, VolumeInit { p, t, y });
        let v_t3 = if tc.twin { 0.5 * tc.v_t3 } else { tc.v_t3 - tc.scroll.map(|sc| sc.volume()).unwrap_or(0.0) };
        let mut volumes = vec![v("サージタンク", self.surge_volume, self.y_intake), v("コンプレッサの入口", tc.v_c1, self.y_intake), v("コンプレッサの出口", tc.v_c2, self.y_intake), v("タービンの入口", v_t3, Y_AIR), v("タービンの出口", tc.v_t4, Y_AIR)];
        if let Some(ic) = tc.intercooler {
            volumes.push(v("インタークーラの出口", ic.v_out, self.y_intake));
        }
        let twin = self.twin_indices();
        if twin.is_some() {
            volumes.push(v("タービンのスクロール 2 の入口", v_t3, Y_AIR));
        }
        // 吸気管の上流のつなぎ先：インタークーラがあればその出口のタンク（容積 5），無ければコンプレッサの出口の容積（容積 2）
        let throttle_vol = if tc.intercooler.is_some() { 5 } else { 2 };
        let atm = |y: [f64; NY]| if self.closed_ends { EndConfig::closed() } else { EndConfig { psi: 1.0, p0: p, t0: t, y0: y } };
        let surge = Link::Volume { index: 0, psi: 1.0 };
        let mut links = vec![[Link::Volume { index: throttle_vol, psi: self.intake_psi }, surge]];
        for k in 0..4 {
            links.push([surge, Link::Cylinder { index: k, intake: true }]);
        }
        for k in 0..4 {
            // twin-scroll：気筒 1・4 は合流部 0，気筒 2・3 は合流部 1（S-24 の手順 7 の 1）
            let j = if tc.twin && (k == 1 || k == 2) { 1 } else { 0 };
            links.push([Link::Cylinder { index: k, intake: false }, Link::Junction { index: j, phi: 0.0 }]);
        }
        links.push([Link::Junction { index: 0, phi: PI }, Link::Volume { index: 3, psi: 1.0 }]);
        links.push([Link::Volume { index: 4, psi: 1.0 }, Link::Fixed(atm(Y_AIR))]);
        links.push([Link::Fixed(atm(self.y_intake)), Link::Volume { index: 1, psi: 1.0 }]);
        if tc.intercooler.is_some() {
            links.push([Link::Volume { index: 2, psi: 1.0 }, Link::Volume { index: 5, psi: 1.0 }]);
        }
        if let Some((_, vb)) = twin {
            links.push([Link::Junction { index: 1, phi: PI }, Link::Volume { index: vb, psi: 1.0 }]);
        }
        if scroll_pipe.is_some() {
            links.push([Link::Volume { index: 3, psi: 1.0 }, Link::Turbine { index: 0 }]);
        }
        let geom = self.cylinder.geom;
        let cylinders = (0..4)
            .map(|k| {
                let mut c = self.cylinder.clone();
                c.name = format!("気筒 {}", k + 1);
                c.offset = off[k];
                let th_n = self.theta0 - off[k];
                let r = geom.volume(PI) / geom.volume(th_n);
                let r = if r > 1.0 { r } else { 1.0 };
                (c, CylinderInit { p: p * r.powf(1.35), t: t * r.powf(0.35), y: self.y_intake, burned: None })
            })
            .collect();
        self.exhaust_heat(&mut pipes, 5..=Self::PIPE_TAIL_TURBO)?;
        if tc.twin {
            let k = 12 + usize::from(tc.intercooler.is_some());
            self.exhaust_heat(&mut pipes, k..=k)?;
        }
        if let Some(cat) = self.catalyst {
            self.insert_catalyst(&mut pipes, &mut volumes, &mut links, Self::PIPE_TAIL_TURBO, &cat)?;
        }
        self.apply_cfl(&mut pipes)?;
        let mut sensors = vec![];
        if let Some((dist, cfg)) = self.sensor {
            let pipe = if tc.sensor_downstream { Self::PIPE_TAIL_TURBO } else { 9 };
            let (c, init) = &pipes[pipe];
            let dx = c.dx[0];
            if !(dist >= 0.0 && dist < dx * init.len() as f64) {
                return Err(SystemError::Config("A/F センサの位置は排気管か尾管の中"));
            }
            sensors.push(crate::sensor::SensorProbe { pipe, cell: ((dist / dx) as usize).min(init.len() - 1), cfg });
        }
        let mut en = Engine::new(self.rpm);
        en.theta0 = self.theta0;
        en.dtheta_max = self.dtheta_max;
        en.dynamics = self.dynamics;
        let w0 = sm.omega;
        let mut valves = match twin {
            None => vec![crate::turbo::VolumeValve { a: 3, b: 4, area: sm.a_wg }],
            Some((_, vb)) => vec![crate::turbo::VolumeValve { a: 3, b: 4, area: 0.5 * sm.a_wg }, crate::turbo::VolumeValve { a: vb, b: 4, area: 0.5 * sm.a_wg }],
        };
        let n_wg = valves.len();
        if tc.recirc.is_some() {
            valves.push(crate::turbo::VolumeValve { a: 2, b: 1, area: 0.0 });
        }
        Ok(SystemParts {
            pipes,
            volumes,
            junctions: if tc.twin { vec![JunctionConfig::new("排気の合流部 A（気筒 1・4）"), JunctionConfig::new("排気の合流部 B（気筒 2・3）")] } else { vec![JunctionConfig::new("排気の合流部")] },
            cylinders,
            links,
            engine: Some(en),
            real: self.real.clone(),
            reactions: self.reactions,
            eta_ref: Some(EtaRef { rho_atm: self.density(p, t, &Y_AIR), surge: Some(0) }),
            // 排気の温度はタービンの入口（管 9 の容積の側の端）で測る（S-22 の手順 3 の 3）．twin-scroll は 2 本の和（S-24 の手順 7 の 3）
            exhaust_limit: self.exhaust_limit.map(|x| crate::system::ExhaustLimit { pipe: 9, left: false, pipe2: twin.map(|t| t.0), ..x }),
            sensors,
            fuel: self.fuel.clone(),
            losses: self.losses,
            loss_split: self.loss_split,
            valve_cd: self.valve_cd,
            scavenging: self.scavenging,
            compressors: vec![crate::turbo::Compressor { inlet: 1, outlet: 2, cfg: tc.comp, omega: w0, mdot0: 0.0 }],
            turbines: vec![crate::turbo::Turbine { inlet: 3, inlet2: twin.map(|t| t.1), outlet: 4, cfg: tc.turb, omega: w0 }],
            valves,
            // 再循環弁（S-25）：コンプレッサの出口の容積 → 入口の容積．圧力差はスロットルの直前の容積とサージタンク
            recirc: tc.recirc.map(|(a_max, dp_open, dp_close)| crate::turbo::Recirc { valve: n_wg, up: throttle_vol, st: 0, a_max, dp_open, dp_close }),
            throttle: self.throttle_move.map(|(psi1, t0, t_th)| crate::turbo::ThrottleMove { pipe: 0, left: true, psi0: self.intake_psi, psi1, t0, t_th }),
            shafts: vec![crate::turbo::Shaft { compressor: 0, turbine: 0, i_tc: tc.i_tc, eta_m: tc.eta_m, omega0: w0 }],
            boost: Some(crate::turbo::BoostControl { volume: throttle_vol, valve: 0, valve2: twin.map(|_| 1), p_target: tc.p_target, a_max: tc.a_wg_max, k_wg: tc.k_wg, on: tc.control, k_p: tc.k_p, psi_wg: tc.psi_wg, throttle: Some((0, true)) }),
            intercooler: tc.intercooler.map(|ic| crate::turbo::IcProbe { pipe: Self::PIPE_IC, tank_in: 2, tank_out: 5, tw: ic.tw }),
            ..Default::default()
        })
    }
}

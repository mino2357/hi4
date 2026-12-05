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
        }
    }

    /// 過給の簡易計算（E-M01〜E-M03．S-22 の手順 4 の 1）．過給が無ければ `None`．
    pub fn simple_match(&self) -> Option<crate::turbo::SimpleResult> {
        let t = self.turbo?;
        let g = self.cylinder.geom;
        let v_d = 4.0 * (g.volume(PI) - g.vc());
        let phi = self.cylinder.injection.and_then(|i| i.phi_target).unwrap_or(1.0);
        let af_st = self.real.as_ref().map_or(14.7, |r| r.af_st());
        let inp = crate::turbo::SimpleInput { comp: t.comp, turb: t.turb, eta_m: t.eta_m, a_wg_max: t.a_wg_max, p01: self.p_atm, t01: self.t_atm, p4: self.p_atm, t03: t.t03, p_target: t.p_target, eta_v: t.eta_v, v_d, rpm: self.rpm, phi, af_st, gas: Gas::air() };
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
        Some(match self.turbo {
            Some(_) => [(Self::PIPE_TAIL_TURBO, false), (Self::PIPE_AIR, true)],
            None => [(if self.egr.is_some() { 10 } else { 9 }, false), (0, true)],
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
            compressors: vec![crate::turbo::Compressor { inlet: 1, outlet: 2, cfg: tc.comp, omega: w0, mdot0: 0.0 }],
            turbines: vec![crate::turbo::Turbine { inlet: 3, inlet2: twin.map(|t| t.1), outlet: 4, cfg: tc.turb, omega: w0 }],
            valves,
            // 再循環弁（S-25）：コンプレッサの出口の容積 → 入口の容積．圧力差はスロットルの直前の容積とサージタンク
            recirc: tc.recirc.map(|(a_max, dp_open, dp_close)| crate::turbo::Recirc { valve: n_wg, up: throttle_vol, st: 0, a_max, dp_open, dp_close }),
            throttle: self.throttle_move.map(|(psi1, t0, t_th)| crate::turbo::ThrottleMove { pipe: 0, left: true, psi0: self.intake_psi, psi1, t0, t_th }),
            shafts: vec![crate::turbo::Shaft { compressor: 0, turbine: 0, i_tc: tc.i_tc, eta_m: tc.eta_m, omega0: w0 }],
            boost: Some(crate::turbo::BoostControl { volume: 0, valve: 0, valve2: twin.map(|_| 1), p_target: tc.p_target, a_max: tc.a_wg_max, k_wg: tc.k_wg, on: tc.control, k_p: tc.k_p, psi_wg: tc.psi_wg, throttle: Some((0, true)) }),
            intercooler: tc.intercooler.map(|ic| crate::turbo::IcProbe { pipe: Self::PIPE_IC, tank_in: 2, tank_out: 5, tw: ic.tw }),
            ..Default::default()
        })
    }
}

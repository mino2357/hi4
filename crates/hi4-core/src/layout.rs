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
        }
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
        System::build(SystemParts {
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
            ..Default::default()
        })
    }
}

#![cfg_attr(feature = "stub", allow(unreachable_code))]
//! hi4 の物理のコア．画面，音，描画，ブラウザに依存しない（D-21）．
//! 式の正本は `docs/model/`．式を実装した所に式の番号（`E-xx`）を書く．

/// 空の実装（feature "stub"）のときだけ，呼ばれたら止まる．
macro_rules! stub {
    () => {
        #[cfg(feature = "stub")]
        todo!("空の実装")
    };
}

pub mod chem;
pub mod cylinder;
pub mod end;
pub mod engine;
pub mod flux;
pub mod gas;
pub mod junction;
pub mod layout;
pub mod loss;
pub mod operating;
pub mod pipe;
pub mod probe;
pub mod fuel;
pub mod sensor;
pub mod sound;
pub mod system;
pub mod thermo;
pub mod turbo;
pub mod wall;

/// 運ぶ成分の数：基底の 4 成分（0 未燃の空気，1 燃料の蒸気，2 既燃ガスの空気由来，3 既燃ガスの燃料由来．和は 1）と，その中の内訳の CO（4），NO（5）．
pub const NY: usize = 6;
/// 未燃の空気だけの組成．
pub const Y_AIR: [f64; NY] = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0];
/// 基底の成分の数（共通の制限の係数を掛ける）．
pub const NB: usize = 4;

pub use end::EndConfig;
pub use flux::Prim;
pub use gas::Gas;
pub use pipe::{EndResult, Error, Limiter, Pipe, PipeConfig};
pub use junction::{JunctionConfig, JunctionStats};
pub use cylinder::{classify, ignition_update, BurnState, BurnedInit, Combustion, CycleClass, ForcedBurn, CycleRecord, IgnState, IgnitionControl, Injection, KnockObs, CylinderConfig, CylinderInit, CylinderState, CylinderWall};
pub use engine::{firing_offsets, CamPhase, CdLaw, Geometry, Valve};
pub use layout::{Catalyst, Duct, Egr, Inline4, Intercooler, Scroll, TurboSetup};
pub use operating::{indicators, run_boost, run_point, BoostPoint, OpOptions, OpPoint, OpResult, Sweep};
pub use system::{ClosedRecord, Replay, ReplayCase, exhaust_mean, phi_target_update, steady_start, Dynamics, Dyno, EgrProbe, EgrRecord, Engine, EtaRef, ExhaustLimit, ExhaustRecord, Link, System, SystemError, SystemParts, VolumeConfig, VolumeInit, VolumeWall};
pub use fuel::{FuelControl, FuelRecord};
pub use sensor::{AfSensor, SensorProbe, SensorRecord, SensorState};
pub use thermo::RealGas;
pub use turbo::{Compressor, CompressorConfig, CompressorState, Recirc, ThrottleMove, Turbine, TurbineConfig, TurbineState, VolumeValve};
pub use wall::{Friction, Heat, MonoMass, WallMass};

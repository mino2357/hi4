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

pub mod end;
pub mod flux;
pub mod gas;
pub mod pipe;
pub mod wall;

/// 運ぶ成分の数（基底の 4 成分．段階 1a では受け身の量）．
pub const NY: usize = 4;

pub use end::EndConfig;
pub use flux::Prim;
pub use gas::Gas;
pub use pipe::{Error, Limiter, Pipe, PipeConfig};
pub use wall::{Friction, Heat};

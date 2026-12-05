//! 計測の口：計算の区間の切り替わりを，外から登録した関数に知らせる（時間の内訳を測る道具のため）．
//! 登録が無ければ何もしない．登録した関数は計算の状態に触れないので，計算の結果は変わらない．時刻は，登録する側（計測の道具）が読む．

use std::sync::OnceLock;

/// 区間の番号．
pub const PREPARE: u8 = 0;
pub const PIPE_BEGIN: u8 = 1;
pub const VOLUMES: u8 = 2;
pub const CYL_STATE: u8 = 3;
pub const CYL_RATE: u8 = 4;
pub const JUNCTION: u8 = 5;
pub const TURBO: u8 = 6;
pub const PIPE_RHS: u8 = 7;
pub const PIPE_UPDATE: u8 = 8;
pub const REACT: u8 = 9;
pub const RECORD: u8 = 10;
pub const SENSOR: u8 = 11;
pub const OUTSIDE: u8 = 12;
pub const PIPE_END: u8 = 13;
pub const PIPE_SOURCE: u8 = 14;
pub const PIPE_PRIM: u8 = 15;
/// 区間の数と名前．
pub const N: usize = 16;
pub const NAMES: [&str; N] = ["ステップの準備（写し，刻み）", "管：ステップの初めの原始変数", "容積の状態と管端のつなぎ", "気筒の状態（2 ゾーン，組成）", "気筒の右辺と燃焼の出来事", "合流部", "過給機と容積の弁", "管：右辺のうち，再構成と流束", "管：更新（段の係数，積算）", "反応の段（管，容積，気筒）", "記録と制御（サイクルの区切り）", "センサと燃料の窓", "ステップの外", "管：右辺のうち，管端の流束", "管：右辺のうち，壁（摩擦，熱）と源の項", "管：段の後の原始変数（温度の逆算，組成）"];

static HOOK: OnceLock<fn(u8)> = OnceLock::new();

/// 区間の切り替わりを受け取る関数を登録する（1 回だけ．2 回目からは何もしない）．
pub fn set(f: fn(u8)) {
    let _ = HOOK.set(f);
}

/// 区間 `id` に入った．
#[inline]
pub fn at(id: u8) {
    if let Some(f) = HOOK.get() {
        f(id);
    }
}

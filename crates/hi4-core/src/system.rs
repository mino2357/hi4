//! 管と容積の系（段階 2a．仕様 S-05）．`docs/model/eq-volume.md` の E-V01〜E-V11，`eq-chem.md` の E-R06，E-R11，E-R12．
//!
//! いくつかの管と，流速を持たない容積を，同じ時間の刻みで進める．SSP-RK3 の各段で，容積の状態を管端の容器の値にし，
//! 管端の面の流束を 1 回だけ求めて，同じ値を向きを反転して容積に足す．このため管と容積の境で，質量，全エネルギー，
//! 各成分の量が丸めの範囲で保存する．

use crate::end::EndConfig;
use crate::flux::Prim;
use crate::gas::Gas;
use crate::pipe::{Error, Pipe, PipeConfig};
use crate::cylinder::{Cylinder, CylinderConfig, CylinderInit, CylinderState, CycleRecord, FL, IK, MB, MU, NQC, UU, YB, YU};
use crate::engine::CYCLE;
use crate::junction::{Branch, Junction, JunctionConfig, JunctionStats};
use crate::thermo::{RealGas, ThermoFail, Warm};
use crate::NY;

/// 容積の壁の熱（E-V10）．
#[derive(Clone, Copy, Debug)]
pub struct VolumeWall {
    /// 熱伝達率 $h_{c,V}$ [W/(m²·K)]
    pub h: f64,
    /// 壁の面積 $A_{w,V}$ [m²]
    pub area: f64,
    /// 壁温 $T_{w,V}$ [K]
    pub tw: f64,
}

/// 容積の設定．
#[derive(Clone, Debug)]
pub struct VolumeConfig {
    /// 名前（誤りを知らせるとき）
    pub name: String,
    /// 体積 $V$ [m³]
    pub volume: f64,
    /// 壁の熱（`None` は断熱）
    pub wall: Option<VolumeWall>,
}

/// 容積の初めの状態．
#[derive(Clone, Copy, Debug)]
pub struct VolumeInit {
    pub p: f64,
    pub t: f64,
    pub y: [f64; NY],
}

/// 管の端のつなぎ先．
#[derive(Clone, Copy, Debug)]
pub enum Link {
    /// 固定した容器（S-02）
    Fixed(EndConfig),
    /// 容積（番号）と開口の比 $\psi$
    Volume { index: usize, psi: f64 },
    /// 向きを扱う合流部（番号）と，合流部から管へ向かう向き $\varphi$ [rad]（S-06．開口の比は 1）
    Junction { index: usize, phi: f64 },
    /// 気筒（番号）の吸気弁（`intake` が真）か排気弁（S-08．開口の比は $C_d A_v(\theta)/A_p$）
    Cylinder { index: usize, intake: bool },
    /// タービン（番号）の 1 次元のスクロール（S-26）：管の右の端を，スクロールの出口の絞りと翼車の絞りの直列（E-T07，E-T10）でタービンの出口の容積へつなぐ
    Turbine { index: usize },
}

/// 回転の設定（S-08．回転数は一定）．
#[derive(Clone, Copy, Debug)]
pub struct Engine {
    /// 回転数 [rpm]，初めのクランク角 [rad]，1 ステップのクランク角の上限 [rad]（既定 0.5°），負荷（カムの位相の表に使う）
    pub rpm: f64,
    pub theta0: f64,
    /// 回転数が自由な運転（S-14）．`None` なら回転数を一定に保つ（`rpm` は初めの回転数）
    pub dynamics: Option<Dynamics>,
    pub dtheta_max: f64,
    pub load: f64,
}

/// 回転数が自由な運転の設定（S-14．E-D03〜E-D08）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dynamics {
    /// クランク軸まわりの慣性モーメント [kg·m²]（既定 0.17），1 気筒の往復質量 [kg]（既定 0.5），クランクケースの圧力 [Pa]（既定 101.325 kPa）
    pub inertia: f64,
    pub m_rec: f64,
    pub p_cc: f64,
    /// 摩擦平均有効圧の定数（E-D06．既定 13.7 kPa，0.005，16.2 kPa·s/m）
    pub f0: f64,
    pub f1: f64,
    pub f2: f64,
    pub dyno: Dyno,
}

/// 動力計（E-D07）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Dyno {
    /// 回転数を保つ制御（目標 [rpm]，比例と積分のゲイン．既定 1.91 N·m·s/rad，5.73 N·m/rad）
    Speed { rpm: f64, kp: f64, ki: f64 },
    /// トルクを与える [N·m]
    Torque(f64),
    /// 回転数を一定に保つ（E-D02．S-15 の手順 2．ガス圧のトルクと摩擦は積んで，軸の仕事を E-A17 で出す）
    Fixed,
}

impl Dyno {
    /// 回転数を保つ制御（既定のゲイン）．
    pub fn speed(rpm: f64) -> Self {
        Dyno::Speed { rpm, kp: 1.91, ki: 5.73 }
    }
}

impl Dynamics {
    pub fn new(dyno: Dyno) -> Self {
        Dynamics { inertia: 0.17, m_rec: 0.5, p_cc: 101_325.0, f0: 13.7e3, f1: 0.005, f2: 16.2e3, dyno }
    }
}

impl Engine {
    /// 回転数を一定に保つ運転（E-D02）．
    pub fn new(rpm: f64) -> Self {
        Engine { rpm, theta0: 0.0, dtheta_max: 0.5f64.to_radians(), load: 0.0, dynamics: None }
    }
    fn omega(&self) -> f64 {
        self.rpm * std::f64::consts::PI / 30.0
    }
}

/// 系を作る材料．
#[derive(Default)]
pub struct SystemParts {
    pub pipes: Vec<(PipeConfig, Vec<Prim>)>,
    pub volumes: Vec<(VolumeConfig, VolumeInit)>,
    pub junctions: Vec<JunctionConfig>,
    pub cylinders: Vec<(CylinderConfig, CylinderInit)>,
    /// 管ごとの左と右のつなぎ先
    pub links: Vec<[Link; 2]>,
    pub engine: Option<Engine>,
    /// 管が無いときの気体と反応の有無（管があれば最初の管の設定を使う）
    pub gas: Option<Gas>,
    pub real: Option<RealGas>,
    pub reactions: bool,
    /// 体積効率の基準（S-13 の手順 3）．無ければ記録の体積効率は NaN
    pub eta_ref: Option<EtaRef>,
    /// 排気の温度の制限（S-16）．無ければ測らない
    pub exhaust_limit: Option<ExhaustLimit>,
    /// EGR 率を測る所（S-17）．無ければ測らない
    pub egr_probe: Option<EgrProbe>,
    /// A/F センサ（S-18）
    pub sensors: Vec<crate::sensor::SensorProbe>,
    /// 燃料の制御（S-19）．無ければ噴射量は指令のまま
    pub fuel: Option<crate::fuel::FuelControl>,
    /// コンプレッサ（S-20）
    pub compressors: Vec<crate::turbo::Compressor>,
    /// 容積の間の弁（S-20 の手順 8．ウェイストゲートも）
    pub valves: Vec<crate::turbo::VolumeValve>,
    /// タービン（S-21）
    pub turbines: Vec<crate::turbo::Turbine>,
    /// 過給機の軸（S-22）．置かなければコンプレッサとタービンは設定の角速度で回る
    pub shafts: Vec<crate::turbo::Shaft>,
    /// 過給圧の制御（S-22．機関が要る）
    pub boost: Option<crate::turbo::BoostControl>,
    /// インタークーラの記録（S-23．機関が要る）
    pub intercooler: Option<crate::turbo::IcProbe>,
    /// スロットルの動き（S-25．E-TH01）
    pub throttle: Option<crate::turbo::ThrottleMove>,
    /// 再循環弁（S-25．E-TH02，E-TH03）
    pub recirc: Option<crate::turbo::Recirc>,
    /// 損失の内訳を入れる（S-29．既定は切．6 成分の気体と機関が要る）
    pub losses: bool,
    /// 仕事で見た損失の分解を入れる（S-30．既定は切．損失の内訳と，回転数が一定の運転が要る）
    pub loss_split: bool,
}

/// 排気の温度の制限（S-16．E-N01，E-N02）．温度を測る所は管 `pipe` の端（`left` なら左）．流量は管の向き（+x）を正とする．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExhaustLimit {
    pub pipe: usize,
    pub left: bool,
    /// 2 つ目の面の管（同じ側の端．twin-scroll の 2 本の排気管の和で測る．S-24 の手順 7 の 3）
    pub pipe2: Option<usize>,
    /// 上限 $T_{lim}$ [K]（既定 1223），当量比の設定の値 $\phi_{set}$ と上限 $\phi_{max}$（既定 1.3），ゲイン $k_T$（既定 1．0 なら測るだけ）
    pub t_lim: f64,
    pub phi_set: f64,
    pub phi_max: f64,
    pub k_t: f64,
}

impl ExhaustLimit {
    /// 既定の値（S-16 の手順 5）．測る所は系を組むときに決める．
    pub fn new(phi_set: f64) -> Self {
        ExhaustLimit { pipe: 0, left: true, pipe2: None, t_lim: 1223.0, phi_set, phi_max: 1.3, k_t: 1.0 }
    }
    /// 測るだけ（$\phi_t$ は $\phi_{set}$ のまま）．
    pub fn probe(phi_set: f64) -> Self {
        ExhaustLimit { k_t: 0.0, phi_max: phi_set, ..Self::new(phi_set) }
    }
}

/// 1 サイクルの排気の温度の記録（S-16 の手順 7）：平均 $\bar T_{ex}$（「無い」なら None），そのサイクルの後の目標の当量比．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExhaustRecord {
    pub t_ex: Option<f64>,
    pub phi_t: f64,
}

/// E-N01：排気の温度の平均．`m_t`，`m`，`m_abs` は 1 サイクルの $\oint \dot m T\,dt$，$\oint \dot m\,dt$，$\oint \lvert\dot m\rvert\,dt$．
/// 正味の流量が十分に正でない（0 以下か，通った量の 1 割より小さい）か，値が有限でなければ「無い」（S-16 の手順 2）．
pub fn exhaust_mean(m_t: f64, m: f64, m_abs: f64) -> Option<f64> {
    if !(m > 0.0 && m >= 0.1 * m_abs) {
        return None;
    }
    let t = m_t / m; // E-N01
    t.is_finite().then_some(t)
}

/// E-N02：次のサイクルの目標の当量比．平均が「無い」か有限でなければ前の値のまま．
pub fn phi_target_update(c: &ExhaustLimit, phi_t: f64, t_ex: Option<f64>) -> f64 {
    match t_ex {
        Some(t) if t.is_finite() => (phi_t + c.k_t * (t - c.t_lim) / c.t_lim).clamp(c.phi_set, c.phi_max), // E-N02
        _ => phi_t,
    }
}

/// EGR 率を測る所（S-17 の手順 4）：EGR の弁の管端（管 `pipe` の端．`left` なら左）．流量は，その端から管の外（吸気側の容積）へ出る向きを正とする．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EgrProbe {
    pub pipe: usize,
    pub left: bool,
}

/// 1 サイクルの EGR の記録（S-17 の手順 5）：EGR 率（E-EG01．分母が正でなければ None），弁を通った質量 [kg]（符号つき），全気筒の吸気弁を通った質量 [kg]．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EgrRecord {
    pub x_egr: Option<f64>,
    pub m_egr: f64,
    pub m_in: f64,
}

/// 体積効率の基準（E-A08．S-13 の手順 3）：大気の密度と，サージタンクの容積の番号（その密度のサイクルの時間の平均を使う）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EtaRef {
    pub rho_atm: f64,
    pub surge: Option<usize>,
}

/// 周期定常の始まり（K-93．S-13 の手順 4）：`x[n][k]` は気筒 n のサイクル k の [IMEP [Pa]，体積効率]．すべての気筒で，連続する 2 サイクルの
/// 相対の差がどちらも `eps` 以下になった最初のサイクル k（k ≥ 1）．IMEP は max(|IMEP|, 101.325 kPa) で割る（ほぼ 0 の値で割らない）．無ければ `None`．
pub fn steady_start(x: &[Vec<[f64; 2]>], eps: f64) -> Option<usize> {
    let n = x.iter().map(|s| s.len()).min()?;
    let scale = |j: usize, v: f64| if j == 0 { v.abs().max(101_325.0) } else { v.abs() };
    (1..n).find(|&k| x.iter().all(|s| (0..2).all(|j| (s[k][j] - s[k - 1][j]).abs() <= eps * scale(j, s[k][j]))))
}

/// 系の誤り（リリースの作成でも返す）．
#[derive(Clone, Debug, PartialEq)]
pub enum SystemError {
    /// 管の誤り（管の番号）
    Pipe { pipe: usize, error: Error },
    /// 容積の密度，圧力，温度が正で有限でないか，温度の逆算か平衡が求まらない
    Volume { name: String, time: f64 },
    /// K-52：つながる管の端のセルの体積の和より小さい容積
    VolumeTooSmall { name: String, min: f64 },
    /// 合流部が解けない（S-06 の手順 3 の 5）
    Junction { name: String, error: Error, time: f64 },
    /// 気筒の状態が求まらない（温度の逆算，2 ゾーンの圧力）
    Cylinder { name: String, time: f64 },
    /// コンプレッサの圧力比が求まらない（S-20 の手順 4 の 2）か，流量が有限でない（番号）
    Compressor { index: usize, time: f64 },
    /// タービンの中間の圧力か落差が求まらない（S-21 の手順 2，3．等エントロピーの膨張の温度が熱物性の範囲の下限を下回るときも）
    Turbine { index: usize, time: f64 },
    /// 設定が正しくない
    Config(&'static str),
}

/// 容積の原始の量（E-V04〜E-V09，E-V11）．
#[derive(Clone, Copy, Debug, Default)]
pub struct VolumeState {
    /// よどみ密度 $\rho_0$（E-V07）
    pub rho: f64,
    /// よどみ圧 $p_0$（E-V08）
    pub p: f64,
    /// 温度 $T_V$（E-V06）
    pub t: f64,
    /// 比内部エネルギー（E-V04）
    pub e: f64,
    /// 凍結した比熱比と気体定数（E-V09）
    pub gamma: f64,
    pub r: f64,
    /// よどみの比全 enthalpy（E-V11）
    pub h: f64,
    pub y: [f64; NY],
}

const NQ: usize = 2 + NY;

struct Volume {
    cfg: VolumeConfig,
    /// 保存量 $m$，$me$，$mY_k$（E-V01〜E-V03）と，ステップの初めの値と右辺
    q: [f64; NQ],
    q0: [f64; NQ],
    k: [f64; NQ],
    st: VolumeState,
    warm: Warm,
    warm_eq: Warm,
}

/// 管にさせる仕事（段の番号と刻み，反応の段の刻み）．
#[derive(Clone, Copy)]
enum PipeWork {
    Stage(usize, f64),
    React(f64),
}

/// 試作：管を並べて進めるための，作業用のスレッドの組（ネイティブだけ．WASM では使わない）．
/// 管は 1 つの段の中で互いに独立なので，管ごとの計算は 1 本のときと同じ（結果はスレッドの数に依らない）．
/// 管の持ち主をスレッドへ渡して，進めた後に返してもらう（参照を渡さないので，安全でないコードは要らない）．
#[cfg(not(target_arch = "wasm32"))]
mod pool {
    use crate::pipe::{Error, Pipe};
    use std::sync::mpsc::{channel, Receiver, Sender};

    /// 管にさせる仕事：RK の段（番号と刻み），反応の段（刻み）．
    #[derive(Clone, Copy)]
    pub enum Work {
        Stage(usize, f64),
        React(f64),
    }

    pub fn run_one(w: Work, p: &mut Pipe) -> Result<(), Error> {
        match w {
            Work::Stage(s, dt) => p.stage(s, dt),
            Work::React(dt) => p.finish_react(dt),
        }
    }

    type Job = (Work, Vec<(usize, Pipe)>);
    type Done = Vec<(usize, Pipe, Result<(), Error>)>;

    pub struct Pool {
        tx: Vec<Sender<Job>>,
        rx: Vec<Receiver<Done>>,
        /// 組ごとの管の番号（組 0 は呼んだスレッドが進める）
        pub groups: Vec<Vec<usize>>,
    }

    impl Pool {
        /// `n` 組に，セルの数が均等に近くなるように管を分ける（大きい管から，いちばん軽い組へ）．
        pub fn new(n: usize, cells: &[usize]) -> Self {
            let n = n.clamp(1, cells.len().max(1));
            let mut order: Vec<usize> = (0..cells.len()).collect();
            order.sort_by(|&a, &b| cells[b].cmp(&cells[a]).then(a.cmp(&b)));
            let mut groups = vec![Vec::new(); n];
            let mut load = vec![0usize; n];
            for i in order {
                let g = (0..n).min_by_key(|&g| (load[g], g)).unwrap_or(0);
                groups[g].push(i);
                load[g] += cells[i];
            }
            for g in groups.iter_mut() {
                g.sort_unstable();
            }
            let (mut tx, mut rx) = (Vec::new(), Vec::new());
            for _ in 1..n {
                let (jt, jr) = channel::<Job>();
                let (dt, dr) = channel::<Done>();
                std::thread::spawn(move || {
                    // 仕事を待つ：段は数百 µs ごとに来るので，しばらくは回って待つ（眠ると，起こすのに段 1 つ分ほどかかる）．長く来なければ眠る
                    let mut idle = 0u32;
                    loop {
                        let job = match jr.try_recv() {
                            Ok(j) => j,
                            Err(std::sync::mpsc::TryRecvError::Disconnected) => break,
                            Err(std::sync::mpsc::TryRecvError::Empty) => {
                                idle += 1;
                                if idle < 2_000_000 {
                                    std::hint::spin_loop();
                                    continue;
                                }
                                match jr.recv() {
                                    Ok(j) => j,
                                    Err(_) => break,
                                }
                            }
                        };
                        idle = 0;
                        let (w, v) = job;
                        let out: Done = v
                            .into_iter()
                            .map(|(i, mut p)| {
                                let r = run_one(w, &mut p);
                                (i, p, r)
                            })
                            .collect();
                        if dt.send(out).is_err() {
                            break;
                        }
                    }
                });
                tx.push(jt);
                rx.push(dr);
            }
            Pool { tx, rx, groups }
        }

        /// 全部の管に同じ仕事をさせる．結果は管の番号の順．
        pub fn run(&self, pipes: &mut Vec<Pipe>, w: Work) -> Vec<Result<(), Error>> {
            let n = pipes.len();
            let mut slots: Vec<Option<Pipe>> = std::mem::take(pipes).into_iter().map(Some).collect();
            for (g, idx) in self.groups.iter().enumerate().skip(1) {
                let job: Vec<(usize, Pipe)> = idx.iter().map(|&i| (i, slots[i].take().expect("管"))).collect();
                self.tx[g - 1].send((w, job)).expect("作業用のスレッド");
            }
            let mut res: Vec<Result<(), Error>> = (0..n).map(|_| Ok(())).collect();
            for &i in &self.groups[0] {
                res[i] = run_one(w, slots[i].as_mut().expect("管"));
            }
            for r in &self.rx {
                // 結果を待つ：回って待つ（すぐ来る）
                let done = loop {
                    match r.try_recv() {
                        Ok(d) => break d,
                        Err(std::sync::mpsc::TryRecvError::Empty) => std::hint::spin_loop(),
                        Err(std::sync::mpsc::TryRecvError::Disconnected) => panic!("作業用のスレッドが止まった"),
                    }
                };
                for (i, p, e) in done {
                    slots[i] = Some(p);
                    res[i] = e;
                }
            }
            *pipes = slots.into_iter().map(|p| p.expect("管")).collect();
            res
        }
    }
}

/// 管と容積の系．
pub struct System {
    /// 試作：管を並べて進めるスレッドの組（`set_threads` で作る．無ければ 1 本ずつ）
    #[cfg(not(target_arch = "wasm32"))]
    pool: Option<pool::Pool>,
    pipes: Vec<Pipe>,
    links: Vec<[Link; 2]>,
    vols: Vec<Volume>,
    juncs: Vec<Junction>,
    cyls: Vec<Cylinder>,
    engine: Option<Engine>,
    gas: Gas,
    real: Option<RealGas>,
    reactions: bool,
    t: f64,
    steps: u64,
    stopped: Option<SystemError>,
    /// 反応で生じた CO と NO の質量（容積の分）[kg]
    produced: [f64; 2],
    /// 容積の壁から入った熱の積算 [J]と，ステップの初めの値
    qwall: f64,
    qwall0: f64,
    /// 反応で生じた量のステップの初めの値
    produced0: [f64; 2],
    /// 体積効率の基準（S-13）
    eta_ref: Option<EtaRef>,
    /// 回転の状態量 [θ，ω，I_T]（S-14 の手順 1），段の初めの値，右辺，ステップの初めの値
    rot: [f64; 3],
    rot0: [f64; 3],
    rot_k: [f64; 3],
    rot_saved: [f64; 3],
    /// 回転の積算（作ってから．段の重みで）：∫ω dt，∫T_g ω dt，∫T_f ω dt，∫T_L ω dt，軸の仕事（E-A17）と，ステップの初めの値
    rot_acc: [f64; 5],
    rot_acc0: [f64; 5],
    /// 排気の温度の制限（S-16）：設定，目標の当量比 φ_t，積算 [∮ṁT dt，∮ṁ dt，∮|ṁ| dt] とステップの初めの値，次の区切りのクランク角，記録
    ex_limit: Option<ExhaustLimit>,
    phi_t: f64,
    ex_acc: [f64; 3],
    ex_acc0: [f64; 3],
    ex_next: f64,
    ex_series: std::collections::VecDeque<ExhaustRecord>,
    /// EGR（S-17）：測る所，積算 [∮ṁ_EGR dt，Σ∮ṁ_in dt] とステップの初めの値，記録
    egr_probe: Option<EgrProbe>,
    egr_acc: [f64; 2],
    egr_acc0: [f64; 2],
    egr_series: std::collections::VecDeque<EgrRecord>,
    /// A/F センサ（S-18）
    sens: Vec<SensorRt>,
    /// 燃料の制御（S-19）
    fuel: Option<crate::fuel::FuelRt>,
    /// コンプレッサ（S-20）と容積の間の弁，コンプレッサの動力の積算 $\int P_c\,dt$ [J]（保存の検査）とステップの初めの値
    comps: Vec<CompRt>,
    valves: Vec<crate::turbo::VolumeValve>,
    comp_work: f64,
    comp_work0: f64,
    /// タービン（S-21）と，仕事率の積算 $\int P_t\,dt$ [J] とステップの初めの値
    turbs: Vec<TurbRt>,
    turb_work: f64,
    turb_work0: f64,
    /// 過給機の軸（S-22）と，軸が受け取った仕事の積算 $\int(\eta_m P_t - P_c)\,dt$ [J]（保存の検査）とステップの初めの値
    shafts: Vec<ShaftRt>,
    shaft_work: f64,
    shaft_work0: f64,
    /// 過給圧の制御（S-22）
    boost: Option<BoostRt>,
    /// インタークーラの記録（S-23）
    ic: Option<IcRt>,
    /// スロットルの動き（S-25）
    throttle: Option<crate::turbo::ThrottleMove>,
    /// 再循環弁（S-25）：設定，開いているか，ステップの初めの値，開いた回数と閉じた回数とステップの初めの値
    recirc: Option<RecircRt>,
    loss: Option<LossRt>,
    split: Option<SplitRt>,
}

/// 気筒 1 つの閉じた区間（吸気弁の閉じから排気弁の開きまで）の記録（S-30 の手順 2）．
#[derive(Clone)]
pub struct ClosedRecord {
    /// 吸気弁の閉じと排気弁の開きの，気筒のクランク角 [rad]（燃焼の上死点が $2\pi$ の倍数）
    pub th_ivc: f64,
    pub th_evo: f64,
    /// 実際の解の図示仕事 $W_c^{(1)}$（E-LB01）[J]，その間に筒内で出た化学エネルギー $E_{rel}$（E-LB11）[J]，その間に噴いた質量 [kg]
    pub w_c1: f64,
    pub e_rel: f64,
    pub m_inj: f64,
    /// 噴射の始まりが閉じた区間の中にあった（計算し直せない．S-30 の手順 3 の 5）
    pub inj_inside: bool,
    /// 実際の燃焼：始まり（上死点からの角度）[rad]，期間 [rad]，燃えた割合，燃えなかったか（失火，遅れて燃えない）
    pub theta_s: f64,
    pub dtb: f64,
    pub eta_b: f64,
    pub misfire: bool,
    /// 吸気弁の閉じの時点：筒内の気体の質量 [kg]，温度 [K]，$c_v$，$R$ [J/(kg·K)]，液体の燃料の質量 [kg]，体積 [m³]．上死点と排気弁の開きの体積 [m³]
    pub m: f64,
    pub t: f64,
    pub cv: f64,
    pub r: f64,
    pub m_liquid: f64,
    pub v_ivc: f64,
    pub v_tdc: f64,
    pub v_evo: f64,
    /// 閉じた区間のステップの数
    pub steps: usize,
    snap: Box<Cylinder>,
    th_sys: f64,
    omega: f64,
    dts: Vec<f64>,
    w0: f64,
    u0: f64,
}

/// 計算し直しの場合（S-30 の手順 3）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ReplayCase {
    /// 何も理想に戻さない（場合 1）
    Actual,
    /// 壁への熱を 0．燃焼の始まりと期間は実際の値（場合 3）
    NoWallHeat,
    /// 壁への熱を 0．上死点での瞬間の燃焼（場合 4）
    InstantTdc,
}

/// 計算し直しの結果：閉じた区間の図示仕事 [J]，筒内の全エネルギー（液体の燃料を含む）の変化 [J]，排気弁の開きの時点の質量（液体を含む），
/// 内部エネルギー，成分，燃えた割合，ステップの数．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Replay {
    pub work: f64,
    pub du: f64,
    pub mass: f64,
    pub energy: f64,
    pub y: [f64; NY],
    pub eta_b: f64,
    pub steps: usize,
}

/// 損失の分解の状態（S-30）：気筒ごとの，開いている記録（吸気弁の閉じから）と，最も新しい記録．
struct SplitRt {
    open: Vec<Option<ClosedRecord>>,
    last: Vec<Option<ClosedRecord>>,
}

/// 損失の内訳の状態（S-29）．
struct LossRt {
    /// 種ごとのモルあたりの低位発熱量 [J/mol] と，燃料の蒸気の低位発熱量 [J/kg]
    hv: ([f64; crate::thermo::NS], f64),
    /// 区切りからの積算：行程ごとの $\int p\,dV$（4 つ），境界の全 enthalpy の流出，燃料の蒸気の流出，化学エネルギーの流出．ステップの初めの値
    acc: [f64; 7],
    acc0: [f64; 7],
    /// 前の区切りの時点の，作ってからの積算（`loss_totals` の並び）と，気筒ごとの噴いた質量
    snap: [f64; 9],
    inj: Vec<f64>,
    /// 段ごとの，大気につないだ管端の流出の気体の化学エネルギー [J/kg]（管，端の順）
    chem: Vec<(usize, bool, f64)>,
    warm: Warm,
    series: std::collections::VecDeque<crate::loss::LossRecord>,
}

impl LossRt {
    /// 大気から流入する気体の，燃料の蒸気を除く化学エネルギー [J/kg]（容器の温度と圧力と組成から．空気なら 0）．求まらなければ 0．
    fn chem_in(&self, p: &Pipe, left: bool, real: Option<&RealGas>) -> f64 {
        let Some(rg) = real else { return 0.0 };
        let c = if left { p.config().left } else { p.config().right };
        let mut w = Warm::default();
        let rho = c.p0 / (rg.r_air() * c.t0);
        match rg.composition(c.t0, rho, &c.y0, &mut w) {
            Ok(n) => n.iter().zip(&self.hv.0).map(|(n, q)| n * q).sum(),
            Err(_) => 0.0,
        }
    }
}

/// 再循環弁の状態（S-25）．
struct RecircRt {
    c: crate::turbo::Recirc,
    open: bool,
    open0: bool,
    n: [usize; 2],
    n0: [usize; 2],
}

/// インタークーラの記録の状態（S-23）：入口の面の $\int\dot m T$，$\int\dot m$，$\int\lvert\dot m\rvert$，出口の面の同じ 3 つ，$\int(p_{in} - p_{out})\,dt$，$\int dt$
/// （段の重みで積む）とステップの初めの値，入口と出口のタンクの圧力の最小と最大（ステップの終わりの値），サイクルの記録．
struct IcRt {
    p: crate::turbo::IcProbe,
    acc: [f64; 8],
    acc0: [f64; 8],
    pmin: [f64; 2],
    pmax: [f64; 2],
    series: std::collections::VecDeque<crate::turbo::IcRecord>,
}

/// 過給機の軸の状態（S-22）：角速度（状態量）とステップの初めの値，右辺，負になって 0 にした回数とステップの初めの値．
struct ShaftRt {
    s: crate::turbo::Shaft,
    omega: f64,
    w0: f64,
    k: f64,
    clamps: usize,
    clamps0: usize,
}

/// 過給圧の制御の状態（S-22）：$\int p_{st}\,dt$，$\int dt$（段の重みで積む）とステップの初めの値，サイクルの記録．
struct BoostRt {
    c: crate::turbo::BoostControl,
    acc: [f64; 2],
    acc0: [f64; 2],
    series: std::collections::VecDeque<crate::turbo::BoostRecord>,
    /// 積分の状態 $A_I$（E-B02．初めはウェイストゲートの面積）
    integ: f64,
}

/// タービンの状態（S-21．状態量は持たない）：瞬時の値と入口の平衡の手がかり．
struct TurbRt {
    t: crate::turbo::Turbine,
    st: crate::turbo::TurbineState,
    warm: Warm,
    /// twin-scroll（S-24）：スクロール 2 と出口の平衡の手がかり，共通の空間（E-W05 の前の値）とステップの初めの値，干渉の積算とステップの初めの値，サイクルの記録
    warm2: [Warm; 2],
    cs: crate::turbo::CommonSpace,
    cs0: crate::turbo::CommonSpace,
    acc: [f64; 4],
    acc0: [f64; 4],
    series: std::collections::VecDeque<crate::turbo::TwinRecord>,
    /// 1 次元のスクロールの管の番号（S-26．右の端がタービン）．`None` なら準定常の形（入口の容積）
    scroll: Option<usize>,
}

/// コンプレッサの状態（S-20）：流量（状態量）とステップの初めの値，右辺，瞬時の値，入口の平衡の手がかり，逆流の時間の積算とステップの初めの値．
struct CompRt {
    c: crate::turbo::Compressor,
    mdot: f64,
    m0: f64,
    k: f64,
    st: crate::turbo::CompressorState,
    warm: Warm,
    rev: f64,
    rev0: f64,
}

/// A/F センサの状態（S-18）：ポンプ電流 I_p（状態量）と段の初めの値，右辺，ステップの初めの値，瞬時の値，
/// サイクルの積算 [∫φ_s dt，∫I_p dt，∫dt] と「無い」時間があったか，それらのステップの初めの値，記録．
struct SensorRt {
    probe: crate::sensor::SensorProbe,
    ip: f64,
    ip0: f64,
    k: f64,
    saved: f64,
    st: crate::sensor::SensorState,
    warm: Warm,
    acc: [f64; 3],
    none: bool,
    acc0: [f64; 3],
    none0: bool,
    series: std::collections::VecDeque<crate::sensor::SensorRecord>,
}

impl System {
    /// 管（設定と初めの状態），容積（設定と初めの状態），管ごとの左と右のつなぎ先から作る．
    pub fn new(pipes: Vec<(PipeConfig, Vec<Prim>)>, volumes: Vec<(VolumeConfig, VolumeInit)>, links: Vec<[Link; 2]>) -> Result<Self, SystemError> {
        Self::with_junctions(pipes, volumes, vec![], links)
    }

    /// 合流部（S-06）も置く．
    pub fn with_junctions(pipes: Vec<(PipeConfig, Vec<Prim>)>, volumes: Vec<(VolumeConfig, VolumeInit)>, junctions: Vec<JunctionConfig>, links: Vec<[Link; 2]>) -> Result<Self, SystemError> {
        Self::build(SystemParts { pipes, volumes, junctions, links, ..Default::default() })
    }

    /// 材料から作る（気筒を含む．S-08）．
    pub fn build(parts: SystemParts) -> Result<Self, SystemError> {
        stub!();
        let SystemParts { pipes, volumes, junctions, cylinders, links, engine, gas: gas_p, real: real_p, reactions: reactions_p, eta_ref, exhaust_limit, egr_probe, sensors, fuel, compressors, valves, turbines, shafts, boost, intercooler, throttle, recirc, losses, loss_split } = parts;
        for sp in &sensors {
            let ok = pipes.get(sp.pipe).is_some_and(|(c, init)| c.real.is_some() && sp.cell < init.len());
            if !(ok && sp.cfg.tau_s >= 1e-3 && sp.cfg.tau_s.is_finite() && sp.cfg.g_af > 0.0 && sp.cfg.p_ref > 0.0 && sp.cfg.k_p >= 0.0 && sp.cfg.k_ref > 0.0) {
                return Err(SystemError::Config("A/F センサ：6 成分の気体の管のセルに置く．時定数は 1 ms 以上，感度と基準の圧力は正"));
            }
        }
        // コンプレッサと容積の間の弁の設定（S-20 のテストの 8）
        for c in &compressors {
            if !(c.inlet != c.outlet && c.inlet < volumes.len() && c.outlet < volumes.len() && c.cfg.valid() && c.omega >= 0.0 && c.omega.is_finite() && c.mdot0.is_finite()) {
                return Err(SystemError::Config("コンプレッサ：違う 2 つの容積をつなぎ，径，気体の柱，slip factor，曲線の幅は正で有限，高さと流量 0 の揚程は 0 以上，角速度は 0 以上の有限"));
            }
        }
        // 1 次元のスクロール（S-26 の手順 1，テストの 6）：管の右の端だけ，1 つのタービンに 1 本，twin-scroll とは組まない
        let mut scrolls: Vec<Option<usize>> = vec![None; turbines.len()];
        for (i, l) in links.iter().enumerate() {
            for (side, l) in l.iter().enumerate() {
                if let Link::Turbine { index } = *l {
                    if side != 1 || index >= turbines.len() || scrolls[index].is_some() || turbines[index].inlet2.is_some() {
                        return Err(SystemError::Config("1 次元のスクロール：管の右の端を，あるタービン（single-scroll）に 1 本だけつなぐ"));
                    }
                    scrolls[index] = Some(i);
                }
            }
        }
        for (k, t) in turbines.iter().enumerate() {
            if scrolls[k].is_some() {
                if !(t.outlet < volumes.len() && t.cfg.valid() && t.omega >= 0.0 && t.omega.is_finite()) {
                    return Err(SystemError::Config("タービン（1 次元のスクロール）：出口の容積があり，径と絞りの面積と最適の速度比は正で有限，効率の最大は 0 より大きく 1 以下，角速度は 0 以上の有限"));
                }
                continue;
            }
            if let Some(i2) = t.inlet2 {
                if !(i2 < volumes.len() && i2 != t.inlet && i2 != t.outlet) {
                    return Err(SystemError::Config("twin-scroll：スクロール 2 の入口はスクロール 1 の入口とも出口とも違う容積"));
                }
            }
            if !(t.inlet != t.outlet && t.inlet < volumes.len() && t.outlet < volumes.len() && t.cfg.valid() && t.omega >= 0.0 && t.omega.is_finite()) {
                return Err(SystemError::Config("タービン：違う 2 つの容積をつなぎ，径と絞りの面積と最適の速度比は正で有限，効率の最大は 0 より大きく 1 以下，角速度は 0 以上の有限"));
            }
        }
        for (i, s) in shafts.iter().enumerate() {
            let dup = shafts[..i].iter().any(|o| o.compressor == s.compressor || o.turbine == s.turbine);
            if !(s.valid() && s.compressor < compressors.len() && s.turbine < turbines.len() && !dup) {
                return Err(SystemError::Config("過給機の軸：あるコンプレッサとタービンを 1 本ずつ，慣性モーメントは正で有限，機械効率は 0 より大きく 1 以下，角速度は 0 以上の有限"));
            }
        }
        if let Some(b) = boost {
            let pos = |x: f64| x > 0.0 && x.is_finite();
            if !(b.volume < volumes.len() && b.valve < valves.len() && pos(b.p_target) && pos(b.a_max) && b.k_wg >= 0.0 && b.k_wg.is_finite() && b.k_p >= 0.0 && b.k_p.is_finite() && (0.0..=1.0).contains(&b.psi_wg) && b.throttle.is_none_or(|(p, _)| p < pipes.len()) && engine.is_some()) {
                return Err(SystemError::Config("過給圧の制御：サージタンクの容積と弁の番号，目標と面積の最大は正で有限，ゲインは 0 以上の有限，下限は 0 から 1，スロットルの管端，機関が要る"));
            }
        }
        if let Some(m) = throttle {
            let ok = m.valid() && links.get(m.pipe).is_some_and(|l| matches!(l[if m.left { 0 } else { 1 }], Link::Volume { .. }));
            if !ok {
                return Err(SystemError::Config("スロットルの動き：容積につないだ管端，開口の比は 0〜1，動かす時間は正で有限"));
            }
        }
        if let Some(r) = recirc {
            if !(r.valid() && r.valve < valves.len() && r.up < volumes.len() && r.st < volumes.len()) {
                return Err(SystemError::Config("再循環弁：弁と容積の番号，最大の面積は正で有限，0 ≤ 閉じる圧力差 < 開く圧力差"));
            }
        }
        if let Some(ic) = intercooler {
            if !(ic.pipe < pipes.len() && ic.tank_in < volumes.len() && ic.tank_out < volumes.len() && ic.tw > 0.0 && ic.tw.is_finite() && engine.is_some()) {
                return Err(SystemError::Config("インタークーラの記録：管と容積の番号，壁温は正で有限，機関が要る"));
            }
        }
        for v in &valves {
            if !(v.a != v.b && v.a < volumes.len() && v.b < volumes.len() && v.area >= 0.0 && v.area.is_finite()) {
                return Err(SystemError::Config("容積の間の弁：違う 2 つの容積をつなぎ，面積は 0 以上の有限"));
            }
        }
        // 燃料の制御の設定（S-19 の手順 1．テストの 4）
        if let Some(f) = &fuel {
            let fin = |x: f64| x.is_finite() && x >= 0.0;
            let ok = fin(f.k_c) && fin(f.k_cyl) && f.c_max > 0.0 && f.c_max.is_finite() && f.theta_del.is_finite() && (f.g.is_empty() || f.g.len() == cylinders.len()) && f.g.iter().all(|&g| g > 0.0 && g.is_finite());
            if !ok {
                return Err(SystemError::Config("燃料の制御：ゲインは 0 以上の有限，補正の上限とばらつきは正で有限，ばらつきは気筒の数だけ"));
            }
            if f.uses_sensor() && f.sensor >= sensors.len() {
                return Err(SystemError::Config("燃料の制御：使うセンサの番号が無い"));
            }
            if f.uses_sensor() && engine.is_none() {
                return Err(SystemError::Config("燃料の制御：補正とずれの推定には機関が要る"));
            }
            if f.common || f.per_cyl {
                let targets: Option<Vec<f64>> = cylinders.iter().map(|(c, _)| c.injection.and_then(|i| i.phi_target)).collect();
                match targets {
                    Some(t) if !t.is_empty() => {
                        if exhaust_limit.is_none() && t.iter().any(|&x| x != t[0]) {
                            return Err(SystemError::Config("燃料の制御：気筒の間で当量比の目標が違う"));
                        }
                    }
                    _ => return Err(SystemError::Config("燃料の制御：補正を入れるには，すべての気筒に当量比の目標が要る")),
                }
            }
        }
        if egr_probe.is_some_and(|e| e.pipe >= pipes.len()) {
            return Err(SystemError::Config("EGR 率を測る管の番号が無い"));
        }
        if let Some(x) = exhaust_limit {
            if !(x.pipe < pipes.len() && x.t_lim > 0.0 && x.phi_set > 0.0 && x.phi_max >= x.phi_set && x.k_t >= 0.0 && x.k_t.is_finite()) {
                return Err(SystemError::Config("排気の温度の制限：管の番号，上限（正），当量比の上限（設定の値以上），ゲイン（0 以上）"));
            }
        }
        if pipes.len() != links.len() || (pipes.is_empty() && cylinders.is_empty() && compressors.is_empty() && turbines.is_empty() && valves.is_empty()) {
            return Err(SystemError::Config("管とつなぎ先の数が合わない"));
        }
        if !cylinders.is_empty() && engine.is_none() {
            return Err(SystemError::Config("気筒には回転の設定が要る"));
        }
        let (gas, real) = match pipes.first() {
            Some(p) => (p.0.gas, p.0.real.clone()),
            None => (gas_p.unwrap_or_else(Gas::air), real_p),
        };
        let reactions = pipes.first().map(|p| p.0.reactions).unwrap_or(reactions_p) && real.is_some();
        if cylinders.iter().any(|(c, _)| c.combustion.is_some()) && real.is_none() {
            return Err(SystemError::Config("燃焼には 6 成分の気体が要る"));
        }
        for (c, _) in &cylinders {
            if let Some(inj) = c.injection {
                if real.is_none() {
                    return Err(SystemError::Config("直噴には 6 成分の気体が要る"));
                }
                if !(inj.tau_ev > 0.0 && inj.dtheta_inj > 0.0 && inj.dtheta_inj < crate::engine::CYCLE && inj.m_inj >= 0.0 && inj.t_l > 0.0) {
                    return Err(SystemError::Config("直噴の設定：気化の時定数と噴射の期間は正，期間は 1 サイクルより短い，噴射量は 0 以上"));
                }
            }
        }
        if pipes.iter().any(|(c, _)| c.double_flux) {
            return Err(SystemError::Config("系では double-flux の管を使えない（管と容積の境でエネルギーが保存しない．Q-10 で採らない比べの選択）"));
        }
        if pipes.iter().any(|(c, _)| c.real.is_some() != real.is_some()) {
            return Err(SystemError::Config("比熱が一定の気体か 6 成分の気体かは，系の全体で同じにする"));
        }
        let mut vols: Vec<Volume> = Vec::with_capacity(volumes.len());
        for (cfg, init) in volumes {
            if !(cfg.volume > 0.0 && init.p > 0.0 && init.t > 0.0) {
                return Err(SystemError::Config("容積の体積，圧力，温度は正"));
            }
            let mut v = Volume { cfg, q: [0.0; NQ], q0: [0.0; NQ], k: [0.0; NQ], st: VolumeState::default(), warm: Warm::default(), warm_eq: Warm::default() };
            let (rho, e) = match &real {
                None => (init.p / (gas.r * init.t), gas.cv() * init.t),
                Some(rg) => {
                    let mut rho = init.p / (rg.r_air() * init.t);
                    let mut pr = rg.props(init.t, rho, &init.y, &mut v.warm).map_err(|_| SystemError::Volume { name: v.cfg.name.clone(), time: 0.0 })?;
                    for _ in 0..50 {
                        rho = init.p / (pr.r * init.t);
                        pr = rg.props(init.t, rho, &init.y, &mut v.warm).map_err(|_| SystemError::Volume { name: v.cfg.name.clone(), time: 0.0 })?;
                    }
                    (rho, pr.e)
                }
            };
            let m = rho * v.cfg.volume;
            v.q[0] = m;
            v.q[1] = m * e;
            for k in 0..NY {
                v.q[2 + k] = m * init.y[k];
            }
            v.st.t = init.t;
            vols.push(v);
        }
        // 気筒（S-08）
        let theta0 = engine.map(|e| e.theta0).unwrap_or(0.0);
        let mut cyls: Vec<Cylinder> = Vec::with_capacity(cylinders.len());
        for (cfg, init) in cylinders {
            let th = theta0 - cfg.offset;
            let name = cfg.name.clone();
            let mut c = Cylinder::new(cfg, &init, th, &gas, &real).map_err(|_| SystemError::Cylinder { name: name.clone(), time: 0.0 })?;
            c.state(th, engine.map(|e| e.omega()).unwrap_or(0.0), &gas, &real).map_err(|_| SystemError::Cylinder { name, time: 0.0 })?;
            c.acc.u_start = c.q[UU];
            c.wref = (c.st.p, c.st.v, c.st.t_u);
            c.acc.cycle = (th / CYCLE).floor() as i64;
            cyls.push(c);
        }
        let mut sys_pipes = Vec::with_capacity(pipes.len());
        for (i, (mut cfg, init)) in pipes.into_iter().enumerate() {
            for (side, l) in links[i].iter().enumerate() {
                let e = match *l {
                    Link::Fixed(e) => e,
                    Link::Volume { index, psi } => {
                        if index >= vols.len() {
                            return Err(SystemError::Config("つなぎ先の容積の番号が無い"));
                        }
                        // 作る時点の容積の状態（段ごとに，その段の容積の状態に置き換える）
                        let v = &vols[index];
                        let m = v.q[0];
                        let y: [f64; NY] = std::array::from_fn(|k| v.q[2 + k] / m);
                        EndConfig { psi, p0: init_pressure(v, &gas, &real), t0: v.st.t, y0: y }
                    }
                    Link::Cylinder { index, intake } => {
                        if index >= cyls.len() {
                            return Err(SystemError::Config("つなぎ先の気筒の番号が無い"));
                        }
                        let c = &cyls[index];
                        let st = c.st;
                        let en = engine.expect("回転の設定");
                        let v = if intake { &c.cfg.intake } else { &c.cfg.exhaust };
                        let th = theta0 - c.cfg.offset;
                        let a_end = if side == 0 { cfg.area[0] } else { cfg.area[cfg.area.len() - 1] };
                        let psi = v.cd * v.area(v.lift(th, v.phase.value(en.rpm, en.load))) / a_end; // E-E01
                        EndConfig { psi, p0: st.p, t0: st.t_u, y0: st.y_u }
                    }
                    Link::Turbine { index } => {
                        // 作る時点のタービンの出口の容積の状態（段ごとに，その段の容積の状態に置き換える）
                        let v = &vols[turbines[index].outlet];
                        let m = v.q[0];
                        let y: [f64; NY] = std::array::from_fn(|k| v.q[2 + k] / m);
                        EndConfig { psi: 1.0, p0: init_pressure(v, &gas, &real), t0: v.st.t, y0: y }
                    }
                    Link::Junction { index, .. } => {
                        if index >= junctions.len() {
                            return Err(SystemError::Config("つなぎ先の合流部の番号が無い"));
                        }
                        // 作る時点は端のセルの気体の容器（段ごとに合流部の解に置き換える）
                        let w = if side == 0 { init[0] } else { init[init.len() - 1] };
                        EndConfig { psi: 1.0, p0: w.p, t0: w.p / (w.rho * gas.r), y0: w.y }
                    }
                };
                if side == 0 { cfg.left = e } else { cfg.right = e }
            }
            let p = Pipe::new(cfg, &init).map_err(|error| SystemError::Pipe { pipe: i, error })?;
            sys_pipes.push(p);
        }
        // K-52：容積は，つながる管の端のセルの体積の和以上
        let mut min = vec![0.0; vols.len()];
        for (i, l) in links.iter().enumerate() {
            for (side, l) in l.iter().enumerate() {
                if let Link::Volume { index, .. } = *l {
                    min[index] += sys_pipes[i].end_cell_volume(side == 0);
                }
            }
        }
        for (v, &mn) in vols.iter().zip(&min) {
            if v.cfg.volume < mn {
                return Err(SystemError::VolumeTooSmall { name: v.cfg.name.clone(), min: mn });
            }
        }
        // 合流部の枝（つなぎ先から作る．2 本以上，上限 8）
        let mut juncs: Vec<Junction> = junctions.into_iter().map(|c| Junction::new(c, vec![])).collect();
        for (i, l) in links.iter().enumerate() {
            for (side, l) in l.iter().enumerate() {
                if let Link::Junction { index, phi } = *l {
                    juncs[index].branches.push(Branch { pipe: i, left: side == 0, phi });
                }
            }
        }
        for j in juncs.iter_mut() {
            if j.branches.len() < 2 || j.branches.len() > crate::junction::MAX_BRANCH {
                return Err(SystemError::Config("合流部の枝は 2 本以上 8 本以下"));
            }
            j.init(&sys_pipes, &gas, &real).map_err(|_| SystemError::Config("合流部の初めの気体が求まらない"))?;
        }
        // 気筒のすきま容積は，つながる管の端のセルの体積の和以上（K-52 と同じ考え．S-08 の手順 7）
        let mut cmin = vec![0.0; cyls.len()];
        for (i, l) in links.iter().enumerate() {
            for (side, l) in l.iter().enumerate() {
                if let Link::Cylinder { index, .. } = *l {
                    cmin[index] += sys_pipes[i].end_cell_volume(side == 0);
                }
            }
        }
        for (c, &mn) in cyls.iter().zip(&cmin) {
            if c.cfg.geom.vc() < mn {
                return Err(SystemError::VolumeTooSmall { name: c.cfg.name.clone(), min: mn });
            }
        }
        let mut s = System {
            #[cfg(not(target_arch = "wasm32"))]
            pool: None,
            pipes: sys_pipes, links, vols, juncs, cyls, engine, gas, real, reactions, t: 0.0, steps: 0, stopped: None, produced: [0.0; 2], qwall: 0.0, qwall0: 0.0, produced0: [0.0; 2], eta_ref, rot: [0.0; 3], rot0: [0.0; 3], rot_k: [0.0; 3], rot_saved: [0.0; 3], rot_acc: [0.0; 5], rot_acc0: [0.0; 5], ex_limit: exhaust_limit, phi_t: exhaust_limit.map(|x| x.phi_set).unwrap_or(f64::NAN), ex_acc: [0.0; 3], ex_acc0: [0.0; 3], ex_next: f64::INFINITY, ex_series: Default::default(), egr_probe, egr_acc: [0.0; 2], egr_acc0: [0.0; 2], egr_series: Default::default(), sens: vec![], fuel: None, comps: vec![], valves, comp_work: 0.0, comp_work0: 0.0, turbs: turbines.into_iter().map(|t| TurbRt { t, st: Default::default(), warm: Warm::default(), warm2: [Warm::default(); 2], cs: Default::default(), cs0: Default::default(), acc: [0.0; 4], acc0: [0.0; 4], series: Default::default(), scroll: None }).collect(), turb_work: 0.0, turb_work0: 0.0, shafts: shafts.into_iter().map(|s| ShaftRt { s, omega: s.omega0, w0: s.omega0, k: 0.0, clamps: 0, clamps0: 0 }).collect(), shaft_work: 0.0, shaft_work0: 0.0, boost: boost.map(|c| BoostRt { c, acc: [0.0; 2], acc0: [0.0; 2], series: Default::default(), integ: f64::NAN }), throttle, recirc: recirc.map(|c| RecircRt { c, open: false, open0: false, n: [0; 2], n0: [0; 2] }), loss: None, split: None, ic: intercooler.map(|p| IcRt { p, acc: [0.0; 8], acc0: [0.0; 8], pmin: [f64::INFINITY; 2], pmax: [f64::NEG_INFINITY; 2], series: Default::default() }) };
        for (t, sc) in s.turbs.iter_mut().zip(scrolls) {
            t.scroll = sc;
        }
        // 損失の内訳（S-29 の手順 1）
        if losses {
            let (Some(rg), Some(_)) = (s.real.as_ref(), s.engine) else {
                return Err(SystemError::Config("損失の内訳：6 成分の気体と機関が要る"));
            };
            let chem = s.links.iter().enumerate().flat_map(|(i, l)| l.iter().enumerate().filter(|(_, x)| matches!(x, Link::Fixed(_))).map(move |(side, _)| (i, side == 0, 0.0))).collect();
            let mut rt = LossRt { hv: rg.heating_values(), acc: [0.0; 7], acc0: [0.0; 7], snap: [0.0; 9], inj: vec![], chem, warm: Warm::default(), series: Default::default() };
            rt.snap = s.loss_totals();
            rt.inj = s.cyls.iter().map(|c| c.injected_total()).collect();
            s.loss = Some(rt);
        }
        // 損失の分解（S-30 の手順 1）
        if loss_split {
            let fixed = s.engine.is_some_and(|e| e.dynamics.is_none_or(|d| matches!(d.dyno, Dyno::Fixed)));
            if !(s.loss.is_some() && fixed) {
                return Err(SystemError::Config("損失の分解：損失の内訳を入れた，回転数が一定の運転だけ"));
            }
            let n = s.cyls.len();
            s.split = Some(SplitRt { open: vec![None; n], last: vec![None; n] });
        }
        s.comps = compressors.into_iter().map(|c| CompRt { c, mdot: c.mdot0, m0: c.mdot0, k: 0.0, st: Default::default(), warm: Warm::default(), rev: 0.0, rev0: 0.0 }).collect();
        let n_cyl = s.cyls.len();
        s.fuel = fuel.map(|f| crate::fuel::FuelRt::new(f, n_cyl));
        // A/F センサ：初めの値は初めの気体の定常の値（S-18 の手順 4 の 1）
        for sp in sensors {
            let st0 = crate::sensor::SensorState { ip: 0.0, ip_ss: 0.0, phi_s: None, x: [0.0; 3], p: 0.0 };
            let mut rt = SensorRt { probe: sp, ip: 0.0, ip0: 0.0, k: 0.0, saved: 0.0, st: st0, warm: Warm::default(), acc: [0.0; 3], none: false, acc0: [0.0; 3], none0: false, series: Default::default() };
            if s.sensor_eval(&mut rt, true).is_err() {
                return Err(SystemError::Config("A/F センサの位置の初めの気体の組成が求まらない"));
            }
            rt.ip = rt.st.ip_ss;
            rt.st.ip = rt.ip;
            rt.st.phi_s = sp.cfg.phi_from_current(rt.ip);
            s.sens.push(rt);
        }
        if let Some(en) = s.engine {
            s.rot = [en.theta0, en.omega(), 0.0];
            s.ex_next = en.theta0 + crate::engine::CYCLE;
        }
        s.volume_states().map_err(|i| SystemError::Volume { name: s.vols[i].cfg.name.clone(), time: 0.0 })?;
        s.turbo(false, 0.0, 0.0).map_err(|e| e.at(0.0))?;
        Ok(s)
    }

    pub fn time(&self) -> f64 {
        self.t
    }
    pub fn steps(&self) -> u64 {
        self.steps
    }
    pub fn pipe(&self, i: usize) -> &Pipe {
        &self.pipes[i]
    }
    pub fn pipe_mut(&mut self, i: usize) -> &mut Pipe {
        &mut self.pipes[i]
    }
    pub fn n_pipes(&self) -> usize {
        self.pipes.len()
    }
    pub fn n_volumes(&self) -> usize {
        self.vols.len()
    }
    /// 合流部の静圧，比全 enthalpy，解き方の記録．
    pub fn junction_state(&self, i: usize) -> (f64, f64, JunctionStats) {
        let j = &self.juncs[i];
        (j.p, j.h, j.stats)
    }
    /// 容積の原始の量（最後に求めた時点）．
    pub fn volume_state(&self, i: usize) -> VolumeState {
        self.vols[i].st
    }
    /// 容積の質量，内部エネルギー，成分の質量．
    pub fn volume_totals(&self, i: usize) -> [f64; NQ] {
        self.vols[i].q
    }
    /// 系の全体の質量，全エネルギー，成分の質量（管と容積の和．保存の検査）．
    pub fn totals(&self) -> [f64; NQ] {
        let mut t = [0.0; NQ];
        for p in &self.pipes {
            let a = p.totals();
            t[0] += a[0];
            t[1] += a[2];
            for k in 0..NY {
                t[2 + k] += a[3 + k];
            }
        }
        for v in &self.vols {
            for (x, q) in t.iter_mut().zip(&v.q) {
                *x += q;
            }
        }
        for c in &self.cyls {
            let (m, u, y) = c.totals();
            t[0] += m;
            t[1] += u;
            for k in 0..NY {
                t[2 + k] += y[k];
            }
            // 液体の燃料（S-11 の手順 6）：質量，エネルギー m_{f,l} h_{f,l}，燃料の成分に数える
            let ml = c.q[FL];
            t[0] += ml;
            t[1] += ml * c.liquid_enthalpy();
            t[3] += ml;
        }
        t
    }

    /// 気筒（S-08）．
    pub fn cylinder(&self, i: usize) -> &Cylinder {
        &self.cyls[i]
    }
    pub fn cylinder_mut(&mut self, i: usize) -> &mut Cylinder {
        &mut self.cyls[i]
    }
    pub fn n_cylinders(&self) -> usize {
        self.cyls.len()
    }
    /// クランク角 [rad]（第 1 気筒の圧縮上死点が 0）．
    pub fn theta(&self) -> f64 {
        if self.engine.is_some() { self.rot[0] } else { 0.0 }
    }
    /// 角速度 [rad/s]（S-14）．
    pub fn omega(&self) -> f64 {
        if self.engine.is_some() { self.rot[1] } else { 0.0 }
    }
    /// 回転の積算（作ってから．段の重みで）：∫ω dt [rad]，∫T_g ω dt，∫T_f ω dt，∫T_L ω dt，軸の仕事（E-A17）[J]（S-14 の手順 9，S-15）．
    pub fn rotation_totals(&self) -> [f64; 5] {
        self.rot_acc
    }
    /// 回転の運動エネルギー $\tfrac12 I\omega^2 + \sum_n \tfrac12 m_{rec}(x'_n\omega)^2$ [J]（回転数が自由なとき．S-14 のテスト 6）．
    pub fn kinetic_energy(&self) -> f64 {
        let Some(d) = self.engine.and_then(|e| e.dynamics) else { return 0.0 };
        let w = self.rot[1];
        let mut ke = 0.5 * d.inertia * w * w;
        for c in &self.cyls {
            let (x1, _) = c.cfg.geom.piston_derivs(self.rot[0] - c.cfg.offset);
            ke += 0.5 * d.m_rec * (x1 * w) * (x1 * w);
        }
        ke
    }
    /// 動力計の制御を替える（回転数が自由なとき．S-14 の手順 7）．
    pub fn set_dyno(&mut self, dyno: Dyno) {
        if let Some(d) = self.engine.as_mut().and_then(|e| e.dynamics.as_mut()) {
            d.dyno = dyno;
        }
    }
    /// A/F センサの瞬時の値と，サイクルごとの記録（古い順．S-18 の手順 7）．
    pub fn sensor_state(&self, i: usize) -> crate::sensor::SensorState {
        self.sens[i].st
    }
    pub fn sensor_series(&self, i: usize) -> impl Iterator<Item = &crate::sensor::SensorRecord> {
        self.sens[i].series.iter()
    }
    pub fn n_sensors(&self) -> usize {
        self.sens.len()
    }
    /// センサのポンプ電流を置く（テストで初めの値を作るとき）．
    pub fn set_sensor_current(&mut self, i: usize, ip: f64) {
        let rt = &mut self.sens[i];
        rt.ip = ip;
        rt.st.ip = ip;
        rt.st.phi_s = rt.probe.cfg.phi_from_current(ip);
    }
    /// センサの位置のセルの気体から，定常のポンプ電流と右辺を求める（E-AF01，E-AF02．S-18 の手順 2〜4）．
    /// `fresh` なら，セルの温度を保存量から求め直す（作った直後．管の熱物性がまだ求まっていない）．
    fn sensor_eval(&self, rt: &mut SensorRt, fresh: bool) -> Result<(), ThermoFail> {
        let rg = self.real.as_ref().ok_or(ThermoFail::OutOfRange)?;
        let p = &self.pipes[rt.probe.pipe];
        let (t, w) = if fresh { p.fresh_cell(rt.probe.cell)? } else { (p.temperature(rt.probe.cell), p.prim(rt.probe.cell)) };
        let x = crate::sensor::mole_fractions(rg, t, w.rho, &w.y, &mut rt.warm)?;
        let ip_ss = rt.probe.cfg.pump_current_ss(x, w.p); // E-AF01
        rt.k = (ip_ss - rt.ip) / rt.probe.cfg.tau_s; // E-AF02
        rt.st = crate::sensor::SensorState { ip: rt.ip, ip_ss, phi_s: rt.probe.cfg.phi_from_current(rt.ip), x, p: w.p }; // E-AF03
        Ok(())
    }
    /// サイクルごとの EGR の記録（古い順．S-17 の手順 5）．
    pub fn egr_series(&self) -> impl Iterator<Item = &EgrRecord> {
        self.egr_series.iter()
    }
    /// 損失の内訳に使う，作ってからの積算（S-29 の手順 3）：摩擦の仕事，軸の仕事，筒内の壁への熱，気体から管と容積の壁へ出た熱，
    /// タービンの仕事，過給機の軸の損失，気体と液体の燃料の全エネルギー，過給機の軸が受け取った仕事，筒内の $\int p\,dV$．
    fn loss_totals(&self) -> [f64; 9] {
        let q_cyl: f64 = self.cyls.iter().map(|c| c.heat_total()).sum();
        let q_pipe: f64 = -(self.pipes.iter().map(|p| p.wall_heat_total()).sum::<f64>() + self.qwall);
        // 過給機の軸の損失（E-A18）：軸のあるタービンの仕事の (1 − η_m)．軸が 1 本のとき，全部のタービンの仕事はその軸のもの
        let w_ftc: f64 = self.shafts.iter().map(|s| (1.0 - s.s.eta_m) * self.turb_work).sum();
        let work: f64 = self.cyls.iter().map(|c| c.work_total()).sum();
        [self.rot_acc[2], self.rot_acc[4], q_cyl, q_pipe, self.turb_work, w_ftc, self.totals()[1], self.shaft_work, work]
    }

    /// 損失の内訳：大気につないだ管端の端のセルの気体の，燃料の蒸気を除く化学エネルギー [J/kg]（混合気 1 kg あたり．E-A22 の $(1 - Y_f)\sum_i w_i H_{u,i}$）を，その段の状態から求める．
    fn loss_boundary_chem(&mut self) -> Result<(), (usize, usize)> {
        let (Some(l), Some(rg)) = (self.loss.as_mut(), self.real.as_ref()) else { return Ok(()) };
        for (pi, left, e) in l.chem.iter_mut() {
            let p = &self.pipes[*pi];
            let cell = if *left { 0 } else { p.n() - 1 };
            let w = p.prim(cell);
            let n = rg.composition(p.temperature(cell), w.rho, &w.y, &mut l.warm).map_err(|_| (*pi, cell))?;
            *e = n.iter().zip(&l.hv.0).map(|(n, q)| n * q).sum(); // E-A22
        }
        Ok(())
    }

    /// 損失の内訳：系のサイクルの区切りで，積んだ量から記録を作る（S-29 の手順 4）．
    fn loss_cycle(&mut self) {
        if self.loss.is_none() {
            return;
        }
        let now = self.loss_totals();
        let inj_now: Vec<f64> = self.cyls.iter().map(|c| c.injected_total()).collect();
        let l = self.loss.as_mut().expect("損失の内訳");
        let d: [f64; 9] = std::array::from_fn(|k| now[k] - l.snap[k]);
        let hu_f = l.hv.1;
        let (mut e_fuel, mut h_liquid) = (0.0, 0.0);
        for (c, (m1, m0)) in self.cyls.iter().zip(inj_now.iter().zip(&l.inj)) {
            let dm = m1 - m0;
            // 液体の燃料の低位発熱量 H_u = H_{u,f} − h_fg（熱物性と同じ基準．S-29 の手順 2）
            let h_fg = c.cfg.injection.map(|i| i.h_fg).unwrap_or(0.0);
            e_fuel += dm * (hu_f - h_fg); // E-A09
            h_liquid += dm * c.liquid_enthalpy();
        }
        let cyc = crate::loss::LossCycle {
            e_fuel,
            h_liquid,
            strokes: [l.acc[0], l.acc[1], l.acc[2], l.acc[3]],
            w_fric: d[0],
            w_brake: d[1],
            q_cyl: d[2],
            q_pipe: d[3],
            w_turb: d[4],
            w_ftc: d[5],
            h_out: l.acc[4],
            fuel_out: l.acc[5],
            chem_out: l.acc[6],
            de_stored: d[6] + d[7],
        };
        if l.series.len() == crate::cylinder::N_REC {
            l.series.pop_front();
        }
        l.series.push_back(crate::loss::breakdown(&cyc, hu_f));
        l.acc = [0.0; 7];
        l.snap = now;
        l.inj = inj_now;
    }

    /// 損失の分解：ステップの終わりに，気筒ごとの閉じた区間の記録を進める（S-30 の手順 2）．
    fn split_track(&mut self, dt: f64) {
        let (Some(_), Some(en), Some(rg), Some(hv)) = (self.split.as_ref(), self.engine, self.real.clone(), self.loss.as_ref().map(|l| l.hv)) else { return };
        let tol = 1e-6 * en.dtheta_max;
        let near = |a: f64, b: f64| {
            let d = (a - b).rem_euclid(CYCLE);
            d < tol || CYCLE - d < tol
        };
        for i in 0..self.cyls.len() {
            let c = &self.cyls[i];
            let th = self.rot[0] - c.cfg.offset;
            let ivc = c.cfg.intake.theta_o + c.cfg.intake.phase.value(en.rpm, en.load) + c.cfg.intake.duration;
            let evo = c.cfg.exhaust.theta_o + c.cfg.exhaust.phase.value(en.rpm, en.load);
            let u_now = c.totals().1 + c.liquid_fuel() * c.liquid_enthalpy();
            let split = self.split.as_mut().expect("損失の分解");
            if let Some(rec) = split.open[i].as_mut() {
                rec.dts.push(dt);
                if near(th, evo) {
                    let mut rec = split.open[i].take().expect("開いている記録");
                    rec.th_evo = th;
                    rec.steps = rec.dts.len();
                    rec.w_c1 = c.work_total() - rec.w0; // E-LB01
                    rec.m_inj = c.injected_total() - rec.snap.injected_total();
                    rec.inj_inside = rec.m_inj > 0.0 && !rec.snap.inj_on;
                    // 実際の燃焼：燃焼の終わりが排気弁の開きと同じステップなら，まだ 2 ゾーンのまま（混ぜるのは次のステップの初め）
                    let b = c.burn;
                    let cb = c.cfg.combustion;
                    let burned = cb.is_some() && (b.phase == 2 || (b.phase == 3 && !b.misfire && !b.late && b.eta_b > 0.0));
                    rec.misfire = !burned;
                    if let (true, Some(cb)) = (burned, cb) {
                        rec.theta_s = b.theta_s - (b.ign_base - CYCLE);
                        rec.dtb = b.dtb;
                        rec.eta_b = if b.phase == 2 { crate::cylinder::wiebe_fraction(&cb, th.min(b.theta_e), b.theta_s, b.dtb) } else { b.eta_b };
                    }
                    // E-LB11：筒内で出た化学エネルギー（求まらなければ記録を捨てる）
                    let h_fg = c.cfg.injection.map(|x| x.h_fg).unwrap_or(0.0);
                    if let (Ok(e0), Ok(e1)) = (rec.snap.chem_energy(&rg, &hv), c.chem_energy(&rg, &hv)) {
                        rec.e_rel = e0 - e1 + (hv.1 - h_fg) * rec.m_inj; // E-LB11
                        split.last[i] = Some(rec);
                    }
                }
            }
            if near(th, ivc) {
                // 吸気弁の閉じ：気筒の状態の写しを取る（1 ゾーン．液体の燃料，燃焼と点火時期の制御の状態，積算を含む）
                let st = c.st;
                let mut w = Warm::default();
                let Ok(pr) = rg.props(st.t_u, st.rho_u, &st.y_u, &mut w) else { continue };
                let g = &c.cfg.geom;
                split.open[i] = Some(ClosedRecord {
                    th_ivc: th,
                    th_evo: f64::NAN,
                    w_c1: 0.0,
                    e_rel: 0.0,
                    m_inj: 0.0,
                    inj_inside: false,
                    theta_s: f64::NAN,
                    dtb: f64::NAN,
                    eta_b: 0.0,
                    misfire: true,
                    m: c.q[crate::cylinder::MU],
                    t: st.t_u,
                    cv: pr.cv,
                    r: pr.r,
                    m_liquid: c.liquid_fuel(),
                    v_ivc: st.v,
                    v_tdc: g.volume(0.0),
                    v_evo: g.volume(evo),
                    steps: 0,
                    snap: Box::new(c.clone()),
                    th_sys: self.rot[0],
                    omega: self.rot[1],
                    dts: vec![],
                    w0: c.work_total(),
                    u0: u_now,
                });
            }
        }
    }

    /// 気筒 `i` の最も新しい閉じた区間の記録（S-30）．無ければ None．
    pub fn closed_record(&self, i: usize) -> Option<&ClosedRecord> {
        self.split.as_ref().and_then(|s| s.last.get(i)).and_then(|r| r.as_ref())
    }

    /// 気筒 `i` の閉じた区間を，筒内だけで計算し直す（S-30 の手順 3）：その気筒 1 つだけの系を作り，吸気弁の閉じの時点の状態の写しから，
    /// 記録した同じ刻みで排気弁の開きまで進める．筒内の式と時間積分は，もとの計算と同じコードを通る．
    pub fn closed_replay(&self, i: usize, case: ReplayCase) -> Result<Replay, SystemError> {
        let rec = self.closed_record(i).ok_or(SystemError::Config("損失の分解：閉じた区間の記録がまだ無い"))?;
        if rec.inj_inside {
            return Err(SystemError::Config("損失の分解：噴射の始まりが閉じた区間の中にある設定は計算し直せない"));
        }
        let en = self.engine.ok_or(SystemError::Config("損失の分解：機関が要る"))?;
        let rg = self.real.clone().ok_or(SystemError::Config("損失の分解：6 成分の気体が要る"))?;
        // 弁が閉じているので，管の状態は効かない．端のセルの小さい管を 2 本つなぐ（刻みの上限は，もとの計算の刻みより長い）
        let pipe = || {
            let mut c = PipeConfig::uniform(self.gas, 3, 0.6, 0.005);
            c.real = Some(rg.clone());
            // 系の「反応を入れるか」は最初の管の設定から決まる（筒内の既燃部の反応速度もそれに従う）ので，もとの系に合わせる
            c.reactions = self.reactions;
            (c, vec![Prim { rho: 101_325.0 / (rg.r_air() * 300.0), u: 0.0, p: 101_325.0, y: crate::Y_AIR }; 3])
        };
        let mut cyl = (*rec.snap).clone();
        match case {
            ReplayCase::Actual => {}
            ReplayCase::NoWallHeat | ReplayCase::InstantTdc => {
                cyl.cfg.wall = None;
                if let Some(cb) = cyl.cfg.combustion.as_mut() {
                    cb.forced = match (case, rec.misfire) {
                        // 燃えなかったサイクルは，瞬間の燃焼でも何も移さない．壁の熱を切った場合は燃焼の式のまま
                        (ReplayCase::InstantTdc, true) => Some(crate::cylinder::ForcedBurn::Tdc { eta_b: 0.0 }),
                        (ReplayCase::InstantTdc, false) => Some(crate::cylinder::ForcedBurn::Tdc { eta_b: rec.eta_b }),
                        (_, false) => Some(crate::cylinder::ForcedBurn::Wiebe { theta_s: rec.theta_s, dtb: rec.dtb }),
                        (_, true) => None,
                    };
                }
            }
        }
        let init = CylinderInit { p: 101_325.0, t: 300.0, y: crate::Y_AIR, burned: None };
        let mut mini = System::build(SystemParts {
            pipes: vec![pipe(), pipe()],
            cylinders: vec![(cyl.cfg.clone(), init)],
            links: vec![[Link::Fixed(EndConfig::closed()), Link::Cylinder { index: 0, intake: true }], [Link::Cylinder { index: 0, intake: false }, Link::Fixed(EndConfig::closed())]],
            engine: Some(en),
            gas: Some(self.gas),
            real: Some(rg),
            reactions: self.reactions,
            ..Default::default()
        })?;
        mini.cyls[0] = cyl;
        mini.rot = [rec.th_sys, rec.omega, 0.0];
        mini.rot0 = mini.rot;
        mini.ex_next = f64::INFINITY;
        let mut steps = 0;
        for &dt in &rec.dts {
            if case == ReplayCase::Actual {
                // 場合 1 は，もとの計算と同じ刻みをそのまま通る
                if mini.step_once(dt)? != dt {
                    return Err(SystemError::Config("損失の分解：計算し直しの刻みが，もとの計算と合わない"));
                }
                steps += 1;
            } else {
                // 理想に戻した場合は，出来事（上死点での瞬間の燃焼）で刻みが分かれることがある
                let mut left = dt;
                while left > 1e-12 * dt {
                    left -= mini.step_once(left)?;
                    steps += 1;
                }
            }
        }
        let c = &mini.cyls[0];
        let (m, u, y) = c.totals();
        let energy = u + c.liquid_fuel() * c.liquid_enthalpy();
        let eta_b = match (c.cfg.combustion, c.burn.phase) {
            (Some(cb), 2) => crate::cylinder::wiebe_fraction(&cb, (mini.rot[0] - c.cfg.offset).min(c.burn.theta_e), c.burn.theta_s, c.burn.dtb),
            _ => c.burn.eta_b,
        };
        Ok(Replay { work: c.work_total() - rec.w0, du: energy - rec.u0, mass: m + c.liquid_fuel(), energy, y, eta_b, steps })
    }

    /// 仕事で見た損失の分解（S-30 の手順 4，5）：各気筒の最も新しい閉じた区間の記録を計算し直し，系の最も新しいサイクルの損失の内訳と組み合わせる．
    pub fn loss_split(&self) -> Result<crate::loss::LossSplit, SystemError> {
        let rec = *self.loss_series().last().ok_or(SystemError::Config("損失の分解：損失の内訳の記録がまだ無い"))?;
        let n = self.cyls.len();
        let (mut w, mut e_rel, mut gamma) = ([0.0; 4], 0.0, 0.0);
        for i in 0..n {
            let r = self.closed_record(i).ok_or(SystemError::Config("損失の分解：閉じた区間の記録がまだ無い"))?;
            w[0] += r.w_c1; // E-LB01
            w[1] += self.closed_replay(i, ReplayCase::NoWallHeat)?.work; // E-LB02
            w[2] += self.closed_replay(i, ReplayCase::InstantTdc)?.work; // E-LB03
            w[3] += crate::loss::frozen_work(r.m, r.t, r.cv, r.r, [r.v_ivc, r.v_tdc, r.v_evo], r.e_rel); // E-LB04
            e_rel += r.e_rel;
            gamma += (1.0 + r.r / r.cv) / n as f64;
        }
        let eps_c = self.cyls[0].cfg.geom.cr;
        Ok(crate::loss::split(w, e_rel, &rec, eps_c, gamma))
    }

    /// 損失の内訳の記録（古い順．S-29）．入れていなければ空．
    pub fn loss_series(&self) -> impl Iterator<Item = &crate::loss::LossRecord> {
        self.loss.iter().flat_map(|l| l.series.iter())
    }

    /// 管 `pipe` の端（`left` が真なら左）のつなぎ先．無い管なら None（S-28：音源の端の確かめ）．
    pub fn end_link(&self, pipe: usize, left: bool) -> Option<Link> {
        self.links.get(pipe).map(|l| l[if left { 0 } else { 1 }])
    }
    /// 容積につないだ管端の開口の比（S-17 の手順 3）．容積につないだ端でなければ None．
    pub fn link_psi(&self, pipe: usize, left: bool) -> Option<f64> {
        match self.links.get(pipe)?[if left { 0 } else { 1 }] {
            Link::Volume { psi, .. } => Some(psi),
            _ => None,
        }
    }
    /// 容積につないだ管端の開口の比を変える（弁．次のステップから使う．S-17 の手順 3）．0〜1 の有限の値でないか，容積につないだ端でなければ誤りを返し，何も変えない．
    pub fn set_link_psi(&mut self, pipe: usize, left: bool, psi: f64) -> Result<(), SystemError> {
        if !(psi.is_finite() && (0.0..=1.0).contains(&psi)) {
            return Err(SystemError::Config("開口の比は 0 以上 1 以下の有限の値"));
        }
        let side = if left { 0 } else { 1 };
        match self.links.get_mut(pipe).map(|l| &mut l[side]) {
            Some(Link::Volume { psi: p, .. }) => {
                *p = psi;
                Ok(())
            }
            _ => Err(SystemError::Config("開口の比を変えられるのは，容積につないだ管端だけ")),
        }
    }
    /// 排気の温度の制限の設定，今の目標の当量比 φ_t，サイクルごとの記録（古い順．S-16 の手順 7）．
    pub fn exhaust_limit(&self) -> Option<ExhaustLimit> {
        self.ex_limit
    }
    pub fn phi_target(&self) -> Option<f64> {
        self.ex_limit.map(|_| self.phi_t)
    }
    pub fn exhaust_series(&self) -> impl Iterator<Item = &ExhaustRecord> {
        self.ex_series.iter()
    }
    /// 負荷（カムの位相の表に使う）を変える．
    pub fn set_load(&mut self, load: f64) {
        if let Some(e) = self.engine.as_mut() {
            e.load = load;
        }
    }
    /// 系の気体．
    pub fn gas(&self) -> (&Gas, &Option<RealGas>) {
        (&self.gas, &self.real)
    }
    /// 反応で生じた CO と NO の質量（管と容積の和）[kg]．
    pub fn produced(&self) -> [f64; 2] {
        let mut s = self.produced;
        for p in &self.pipes {
            let a = p.produced();
            s[0] += a[0];
            s[1] += a[1];
        }
        s
    }
    /// 容積の壁から入った熱の積算 [J]．
    pub fn volume_heat(&self) -> f64 {
        self.qwall
    }

    /// 固定した容器のつなぎ先を変える（管 `pipe` の左か右）．
    pub fn set_fixed(&mut self, pipe: usize, left: bool, e: EndConfig) -> Result<(), SystemError> {
        let side = if left { 0 } else { 1 };
        if !matches!(self.links[pipe][side], Link::Fixed(_)) {
            return Err(SystemError::Config("容積につないだ端は，固定した容器に替えられない"));
        }
        self.links[pipe][side] = Link::Fixed(e);
        let p = &mut self.pipes[pipe];
        let (l, r) = if left { (e, p.config().right) } else { (p.config().left, e) };
        p.set_input(l, r).map_err(|error| SystemError::Pipe { pipe, error })
    }

    /// 容積の原始の量（E-V04〜E-V09，E-V11）．求まらない容積の番号を返す．
    fn volume_states(&mut self) -> Result<(), usize> {
        for (i, v) in self.vols.iter_mut().enumerate() {
            let m = v.q[0];
            if !(m > 0.0 && m.is_finite()) {
                return Err(i);
            }
            let rho = m / v.cfg.volume; // E-V07
            let e = v.q[1] / m; // E-V04
            let y: [f64; NY] = std::array::from_fn(|k| v.q[2 + k] / m); // E-V05
            let (t, r, gamma) = match &self.real {
                None => (self.gas.temperature(e), self.gas.r, self.gas.gamma),
                Some(rg) => {
                    let (t, pr) = rg.temperature(rho, e, &y, v.st.t, &mut v.warm).map_err(|_| i)?; // E-V06
                    (t, pr.r, (pr.cv + pr.r) / pr.cv) // E-V09（凍結した比熱比）
                }
            };
            let p = rho * r * t; // E-V08
            if !(p > 0.0 && p.is_finite() && t > 0.0) {
                return Err(i);
            }
            v.st = VolumeState { rho, p, t, e, gamma, r, h: e + p / rho, y }; // E-V11
        }
        Ok(())
    }

    /// 容積につないだ管端の容器の値を，容積の状態にする（S-05 の手順 3）．
    fn connect(&mut self) {
        for (i, l) in self.links.iter().enumerate() {
            for (side, l) in l.iter().enumerate() {
                if let Link::Volume { index, psi } = *l {
                    let st = self.vols[index].st;
                    // 容積による合流部も同じ：管端は容積のよどみ圧と比全 enthalpy をそのまま見る（E-J06，E-J07）
                    let e = EndConfig { psi, p0: st.p, t0: st.t, y0: st.y };
                    self.pipes[i].set_end_vessel(side == 0, e, st.gamma, st.r, st.h);
                }
                if let Link::Turbine { index } = *l {
                    // 1 次元のスクロール（S-26 の手順 2 の 2）：逆流の容器はタービンの出口の容積（$p_4$，$T_4$，$h_4$，組成）
                    let st = self.vols[self.turbs[index].t.outlet].st;
                    let e = EndConfig { psi: 1.0, p0: st.p, t0: st.t, y0: st.y };
                    self.pipes[i].set_end_vessel(side == 0, e, st.gamma, st.r, st.h);
                }
            }
        }
    }

    /// 気筒の状態をクランク角 `theta` で求め，弁につないだ管端の容器の値にする（S-08 の手順 4）．2 ゾーンで弁が開いていれば 1 ゾーンに混ぜる．
    fn cylinder_states(&mut self, theta: f64, omega: f64) -> Result<(), usize> {
        let Some(en) = self.engine else { return Ok(()) };
        for (i, c) in self.cyls.iter_mut().enumerate() {
            let th = theta - c.cfg.offset;
            let open = |v: &crate::engine::Valve| v.lift(th, v.phase.value(en.rpm, en.load)) > 0.0;
            if c.st.two && (open(&c.cfg.intake) || open(&c.cfg.exhaust)) {
                c.merge(); // S-08 の手順 5 の 9
            }
            c.state(th, omega, &self.gas, &self.real).map_err(|_| i)?;
        }
        for (i, l) in self.links.iter().enumerate() {
            for (side, l) in l.iter().enumerate() {
                if let Link::Cylinder { index, intake } = *l {
                    let c = &self.cyls[index];
                    let st: CylinderState = c.st;
                    let v = if intake { &c.cfg.intake } else { &c.cfg.exhaust };
                    let th = theta - c.cfg.offset;
                    let a_end = self.pipes[i].end_flux_value(side == 0).1;
                    let psi = v.cd * v.area(v.lift(th, v.phase.value(en.rpm, en.load))) / a_end; // E-E01，E-L01，E-L02
                    let e = EndConfig { psi, p0: st.p, t0: st.t_u, y0: st.y_u };
                    self.pipes[i].set_end_vessel(side == 0, e, st.gamma, st.r, st.h);
                }
            }
        }
        Ok(())
    }

    /// 試作：管を並べて進めるスレッドの数を決める（1 以下なら 1 本ずつ．ネイティブだけ．結果はスレッドの数に依らない）．
    #[cfg(not(target_arch = "wasm32"))]
    pub fn set_threads(&mut self, n: usize) {
        let cells: Vec<usize> = self.pipes.iter().map(|p| p.n()).collect();
        self.pool = (n > 1).then(|| pool::Pool::new(n, &cells));
    }

    /// 全部の管に同じ仕事（段，反応の段）をさせる．誤りがあれば，番号がいちばん小さい管のものを返す．
    fn pipes_all(&mut self, w: PipeWork) -> Option<(usize, crate::pipe::Error)> {
        #[cfg(not(target_arch = "wasm32"))]
        if let Some(pool) = self.pool.as_ref() {
            let pw = match w {
                PipeWork::Stage(s, dt) => pool::Work::Stage(s, dt),
                PipeWork::React(dt) => pool::Work::React(dt),
            };
            return pool.run(&mut self.pipes, pw).into_iter().enumerate().find_map(|(i, r)| r.err().map(|e| (i, e)));
        }
        for i in 0..self.pipes.len() {
            let r = match w {
                PipeWork::Stage(s, dt) => self.pipes[i].stage(s, dt),
                PipeWork::React(dt) => self.pipes[i].finish_react(dt),
            };
            if let Err(e) = r {
                return Some((i, e));
            }
        }
        None
    }

    fn abort_all(&mut self, e: SystemError) -> SystemError {
        let n = self.pipes.len();
        self.abort_begun(e, n)
    }

    /// 止めて，ステップの前の状態に戻す．`begun` は，このステップの begin_step を済ませた管の数（それより後の管は触らない）．
    fn abort_begun(&mut self, e: SystemError, begun: usize) -> SystemError {
        for p in self.pipes.iter_mut().take(begun) {
            let _ = p.abort(Error::Config("系の中の別の部分で止めた"));
        }
        for v in self.vols.iter_mut() {
            v.q = v.q0;
        }
        for j in self.juncs.iter_mut() {
            j.restore();
        }
        for c in self.cyls.iter_mut() {
            c.q = c.saved;
            c.q0 = c.saved;
            c.st = c.saved_st;
            c.acc = c.acc0;
            c.last = c.last0;
            c.work_sum = c.work_sum0;
            c.heat_sum = c.heat_sum0;
            c.burn = c.burn0;
            c.made = [0.0; 2];
            c.inj_on = c.inj_on0;
            c.inj_sum = c.inj_sum0;
        }
        self.qwall = self.qwall0;
        self.produced = self.produced0;
        if let Some(l) = self.loss.as_mut() {
            l.acc = l.acc0;
        }
        self.rot = self.rot_saved;
        self.rot_acc = self.rot_acc0;
        self.ex_acc = self.ex_acc0;
        self.egr_acc = self.egr_acc0;
        for rt in self.sens.iter_mut() {
            rt.ip = rt.saved;
            rt.st.ip = rt.saved;
            rt.acc = rt.acc0;
            rt.none = rt.none0;
        }
        if let Some(f) = self.fuel.as_mut() {
            f.win.clone_from(&f.win0);
        }
        for c in self.comps.iter_mut() {
            c.mdot = c.m0;
            c.rev = c.rev0;
        }
        self.comp_work = self.comp_work0;
        self.turb_work = self.turb_work0;
        self.shaft_work = self.shaft_work0;
        for t in self.turbs.iter_mut() {
            t.cs = t.cs0;
            t.acc = t.acc0;
        }
        for s in self.shafts.iter_mut() {
            s.omega = s.w0;
            s.clamps = s.clamps0;
        }
        if let Some(b) = self.boost.as_mut() {
            b.acc = b.acc0;
        }
        if let Some(c) = self.ic.as_mut() {
            c.acc = c.acc0;
        }
        // 再循環弁の開閉と面積をステップの初めに戻す（利用者の指摘）．スロットルは今の時刻の値に戻す
        if let Some(r) = self.recirc.as_mut() {
            r.open = r.open0;
            r.n = r.n0;
            self.valves[r.c.valve].area = if r.open { r.c.a_max } else { 0.0 };
        }
        if let Some(m) = self.throttle {
            let side = if m.left { 0 } else { 1 };
            if let Link::Volume { psi, .. } = &mut self.links[m.pipe][side] {
                *psi = crate::turbo::throttle_psi(&m, self.t);
            }
        }
        let _ = self.volume_states();
        self.stopped = Some(e.clone());
        e
    }

    /// 1 ステップ進める（S-05 の手順 4）．`dt_max` より長くは進めない．進んだ時間を返す．
    pub fn step_once(&mut self, dt_max: f64) -> Result<f64, SystemError> {
        stub!();
        if let Some(e) = &self.stopped {
            return Err(e.clone());
        }
        crate::probe::at(crate::probe::PREPARE);
        // 容積，合流部，積算の写しを先に取る（管の begin_step が途中で失敗しても戻せるように）
        for v in self.vols.iter_mut() {
            v.q0 = v.q;
        }
        for j in self.juncs.iter_mut() {
            j.save();
        }
        self.qwall0 = self.qwall;
        self.produced0 = self.produced;
        if let Some(l) = self.loss.as_mut() {
            l.acc0 = l.acc;
        }
        for c in self.cyls.iter_mut() {
            c.saved = c.q;
            c.saved_st = c.st;
            c.q0 = c.q;
            c.acc0 = c.acc;
            c.last0 = c.last;
            c.work_sum0 = c.work_sum;
            c.heat_sum0 = c.heat_sum;
            c.burn0 = c.burn;
            c.made = [0.0; 2];
            c.inj_on0 = c.inj_on;
            c.inj_sum0 = c.inj_sum;
        }
        self.rot_saved = self.rot;
        self.rot_acc0 = self.rot_acc;
        self.ex_acc0 = self.ex_acc;
        self.egr_acc0 = self.egr_acc;
        for rt in self.sens.iter_mut() {
            rt.saved = rt.ip;
            rt.ip0 = rt.ip;
            rt.acc0 = rt.acc;
            rt.none0 = rt.none;
        }
        if let Some(f) = self.fuel.as_mut() {
            f.win0.clone_from(&f.win);
        }
        for c in self.comps.iter_mut() {
            c.m0 = c.mdot;
            c.rev0 = c.rev;
        }
        self.comp_work0 = self.comp_work;
        self.turb_work0 = self.turb_work;
        self.shaft_work0 = self.shaft_work;
        for t in self.turbs.iter_mut() {
            t.cs0 = t.cs;
            t.acc0 = t.acc;
        }
        for s in self.shafts.iter_mut() {
            s.w0 = s.omega;
            s.clamps0 = s.clamps;
        }
        if let Some(b) = self.boost.as_mut() {
            b.acc0 = b.acc;
        }
        if let Some(c) = self.ic.as_mut() {
            c.acc0 = c.acc;
        }
        // 再循環弁の開閉（E-TH02．ステップの初めの容積の状態で決め，ステップの中では変えない．S-25 の手順 2 の 2）
        if let Some(r) = self.recirc.as_mut() {
            r.open0 = r.open;
            r.n0 = r.n;
            let dp = self.vols[r.c.up].st.p - self.vols[r.c.st].st.p;
            let open = crate::turbo::recirc_update(r.open, dp, r.c.dp_open, r.c.dp_close); // E-TH02
            if open != r.open {
                r.n[if open { 0 } else { 1 }] += 1;
            }
            r.open = open;
            self.valves[r.c.valve].area = if open { r.c.a_max } else { 0.0 }; // E-TH02，E-TH03
        }
        let mut dt = dt_max;
        // センサの応答（E-AF02）も時定数 τ_s の減衰（S-18 の手順 4 の 2）
        for rt in &self.sens {
            dt = dt.min(rt.probe.cfg.tau_s);
        }
        // 気化（E-I03）は時定数 τ_ev の減衰なので，刻みを τ_ev 以下にする（RK3 の安定の範囲．小さい τ_ev を設定しても振動しない）
        for c in &self.cyls {
            if let Some(inj) = c.cfg.injection {
                dt = dt.min(inj.tau_ev);
            }
        }
        if let Some(en) = self.engine.as_mut() {
            // 回転数が自由なら，カムの位相の表に使う回転数は今の回転数
            if en.dynamics.is_some() {
                en.rpm = self.rot[1] * 30.0 / std::f64::consts::PI;
            }
        }
        // 刻みの見積もりの角速度（段の初め．0 以下なら角度で刻みを決めない．S-14 の手順 5）
        let w0 = self.rot[1];
        if let (Some(en), true) = (self.engine, w0 > 0.0) {
            dt = dt.min(en.dtheta_max / w0); // S-08 の手順 6
            // 系のサイクルの区切り（θ0 + 4πk）でステップを切る．サイクルごとの記録（S-16〜S-18）の有無で刻みが変わらないように，機関があればいつも切る（S-18 の手順 8，K-110）
            let d = self.ex_next - self.rot[0];
            if d > 1e-6 * en.dtheta_max {
                dt = dt.min(d / w0);
            }
            // 噴射の始まりと終わりでステップがちょうど終わるように（S-11 の手順 2 の 1．丸めの大きさの残りは越えたものとする）
            let (th, tol) = (self.theta(), 1e-6 * en.dtheta_max);
            for c in &self.cyls {
                if let Some(d) = c.inj_next(th - c.cfg.offset, tol) {
                    dt = dt.min(d / w0);
                }
                // 燃焼の出来事の角度でもちょうど切る
                if let Some(d) = c.burn_next(th - c.cfg.offset, tol) {
                    dt = dt.min(d / w0);
                }
                // ずれの推定の窓の境でもちょうど切る（S-19 の手順 4 の 1）
                if let Some(d) = self.fuel.as_ref().and_then(|f| f.cfg.windows().then(|| win_next(&c.cfg.exhaust, &en, f.cfg.theta_del, th - c.cfg.offset, tol)).flatten()) {
                    dt = dt.min(d / w0);
                }
                // 吸気弁の閉じ（サイクルの記録の区切り）でもちょうど切る
                let iv = &c.cfg.intake;
                let d = (iv.theta_o + iv.phase.value(en.rpm, en.load) + iv.duration - (th - c.cfg.offset)).rem_euclid(crate::engine::CYCLE);
                if d > tol {
                    dt = dt.min(d / w0);
                }
                // 損失の分解を入れたときは，排気弁の開きでもちょうど切る（S-30 の手順 1）
                if self.split.is_some() {
                    let ev = &c.cfg.exhaust;
                    let d = (ev.theta_o + ev.phase.value(en.rpm, en.load) - (th - c.cfg.offset)).rem_euclid(crate::engine::CYCLE);
                    if d > tol {
                        dt = dt.min(d / w0);
                    }
                }
            }
        }
        crate::probe::at(crate::probe::PIPE_BEGIN);
        for i in 0..self.pipes.len() {
            match self.pipes[i].begin_step() {
                Ok(d) => dt = dt.min(d),
                // 戻すのは，このステップを始めた管（0..i．i は自分で戻した）だけ
                Err(error) => return Err(self.abort_begun(SystemError::Pipe { pipe: i, error }, i)),
            }
        }
        crate::probe::at(crate::probe::CYL_RATE);
        let theta_start = self.theta();
        let omega = self.omega();
        self.rot0 = self.rot;
        // 燃焼の出来事（点火，燃焼の始まり，終わり．S-09）はステップの初めのクランク角で見る
        for i in 0..self.cyls.len() {
            let th = theta_start - self.cyls[i].cfg.offset;
            // 出来事の角度でちょうど切ったステップでは，丸めで初めの角度がわずかに手前になるので，許す幅を足して見る
            let tol_ev = self.engine.map(|e| 1e-6 * e.dtheta_max).unwrap_or(0.0);
            if self.cyls[i].events(th + tol_ev, omega, &self.real).is_err() {
                let name = self.cyls[i].cfg.name.clone();
                return Err(self.abort_all(SystemError::Cylinder { name, time: self.t }));
            }
            let tol = self.engine.map(|e| 1e-6 * e.dtheta_max).unwrap_or(0.0);
            let phi_t = self.ex_limit.map(|_| self.phi_t);
            // E-N04：噴射量の倍率（S-19 の手順 2）．正で有限でなければ止める
            let mult = self.fuel.as_ref().map_or(1.0, |f| f.mult(i));
            if !(mult > 0.0 && mult.is_finite()) {
                let name = self.cyls[i].cfg.name.clone();
                return Err(self.abort_all(SystemError::Cylinder { name, time: self.t }));
            }
            // ずれの推定の窓（S-19 の手順 4 の 1）：窓に入ったら積算を 0 にし，出たら平均を残す
            if let (Some(f), Some(en)) = (self.fuel.as_mut(), self.engine) {
                if f.cfg.windows() {
                    let ev = &self.cyls[i].cfg.exhaust;
                    let pos = (th - ev.theta_o - ev.phase.value(en.rpm, en.load) - f.cfg.theta_del).rem_euclid(crate::engine::CYCLE);
                    let on = pos < std::f64::consts::PI - tol || pos > crate::engine::CYCLE - tol;
                    let w = &mut f.win[i];
                    if on && !w.on {
                        w.acc = 0.0;
                        w.none = false;
                    }
                    if !on && w.on {
                        w.done = Some((!w.none).then(|| w.acc / std::f64::consts::PI)); // E-N06
                    }
                    w.on = on;
                }
            }
            let c = &mut self.cyls[i];
            c.phi_override = phi_t; // S-16 の手順 4
            c.fuel_mult = mult;
            c.inj_event(th, tol);
            c.q0 = c.q;
        }
        // SSP-RK3 の段（段のクランク角と角速度は回転の状態量の段の値．回転数が一定なら t，t + Δt，t + Δt/2 の値）
        for (s, &(a, b, wgt)) in crate::pipe::SSP_RK3.iter().enumerate() {
            let (th_s, om_s) = (self.rot[0], self.rot[1]);
            // スロットルの開口の比（E-TH01．段の時刻 t，t + Δt，t + Δt/2．S-25 の手順 1）
            if let Some(m) = self.throttle {
                let ts = self.t + dt * [0.0, 1.0, 0.5][s];
                let side = if m.left { 0 } else { 1 };
                if let Link::Volume { psi, .. } = &mut self.links[m.pipe][side] {
                    *psi = crate::turbo::throttle_psi(&m, ts);
                }
            }
            crate::probe::at(crate::probe::VOLUMES);
            // (a) 容積と気筒の原始の量，(b) 管端の容器の値
            if let Err(i) = self.volume_states() {
                let name = self.vols[i].cfg.name.clone();
                return Err(self.abort_all(SystemError::Volume { name, time: self.t }));
            }
            self.connect();
            crate::probe::at(crate::probe::CYL_STATE);
            if let Err(i) = self.cylinder_states(th_s, om_s) {
                let name = self.cyls[i].cfg.name.clone();
                return Err(self.abort_all(SystemError::Cylinder { name, time: self.t }));
            }
            self.rotation_rates(th_s, om_s, wgt, dt);
            crate::probe::at(crate::probe::SENSOR);
            // A/F センサ：その段のセルの気体から右辺を求め，換算した当量比を段の重みで積む（S-18 の手順 4，7）
            let mut sens = std::mem::take(&mut self.sens);
            let mut bad = None;
            for rt in sens.iter_mut() {
                if self.sensor_eval(rt, false).is_err() {
                    bad = Some((rt.probe.pipe, rt.probe.cell));
                    break;
                }
                match rt.st.phi_s {
                    Some(phi) => rt.acc[0] += wgt * dt * phi,
                    None => rt.none = true,
                }
                rt.acc[1] += wgt * dt * rt.ip;
                rt.acc[2] += wgt * dt;
            }
            self.sens = sens;
            if let Some((pipe, cell)) = bad {
                return Err(self.abort_all(SystemError::Pipe { pipe, error: Error::NonPhysical { cell, time: self.t } }));
            }
            // ずれの推定の窓：∫φ_s dθ を段の重みで積む（dθ = ω dt．S-19 の手順 4 の 2）
            if let Some(f) = self.fuel.as_mut() {
                if f.cfg.windows() {
                    let phi = self.sens[f.cfg.sensor].st.phi_s;
                    for w in f.win.iter_mut().filter(|w| w.on) {
                        match phi {
                            Some(p) => w.acc += wgt * dt * om_s * p, // E-N06
                            None => w.none = true,
                        }
                    }
                }
            }
            crate::probe::at(crate::probe::CYL_RATE);
            let en = self.engine;
            for i in 0..self.cyls.len() {
                let c = &mut self.cyls[i];
                c.k = [0.0; NQC];
                c.k[UU] = -c.st.p * c.st.dvdt; // E-Z03，E-Z04 の和の仕事の項
                c.acc.work += wgt * dt * c.st.p * c.st.dvdt;
                c.work_sum += wgt * dt * c.st.p * c.st.dvdt;
                let th = th_s - c.cfg.offset;
                if let Some(l) = self.loss.as_mut() {
                    // 行程ごとの p dV（S-29 の手順 3 の 2）：その段の気筒のクランク角で，膨張，排気，吸気，圧縮に分ける
                    let k = ((th.rem_euclid(CYCLE) / std::f64::consts::PI) as usize).min(3);
                    l.acc[k] += wgt * dt * c.st.p * c.st.dvdt; // E-A10，E-A11
                }
                let closed = match en {
                    Some(e) => {
                        let (iv, ev) = (&c.cfg.intake, &c.cfg.exhaust);
                        iv.lift(th, iv.phase.value(e.rpm, e.load)) == 0.0 && ev.lift(th, ev.phase.value(e.rpm, e.load)) == 0.0
                    }
                    None => true,
                };
                if c.sources(th, om_s, wgt, dt, &self.real, closed).is_err() {
                    let name = c.cfg.name.clone();
                    return Err(self.abort_all(SystemError::Cylinder { name, time: self.t }));
                }
            }
            crate::probe::at(crate::probe::JUNCTION);
            // 合流部を解き，枝の管端の解を管に渡す（S-06）
            for jn in 0..self.juncs.len() {
                if let Err(error) = self.juncs[jn].solve(&mut self.pipes, &self.gas, &self.real) {
                    let name = self.juncs[jn].cfg.name.clone();
                    return Err(self.abort_all(SystemError::Junction { name, error, time: self.t }));
                }
            }
            crate::probe::at(crate::probe::TURBO);
            for v in self.vols.iter_mut() {
                v.k = [0.0; NQ];
                if let Some(w) = v.cfg.wall {
                    let q = w.h * w.area * (w.tw - v.st.t); // E-V10
                    v.k[1] += q;
                    self.qwall += wgt * dt * q;
                }
            }
            // コンプレッサと容積の間の弁の流れ（S-20 の手順 3〜8）
            if let Err(e) = self.turbo(true, wgt, dt) {
                let t = self.t;
                return Err(self.abort_all(e.at(t)));
            }
            // 損失の内訳：大気につないだ管端の，流出する気体（端のセル）の化学エネルギー（S-29 の手順 3 の 7．管を進める前の，その段の状態から）
            if let Err((pipe, cell)) = self.loss_boundary_chem() {
                return Err(self.abort_all(SystemError::Pipe { pipe, error: Error::NonPhysical { cell, time: self.t } }));
            }
            // 管の段（管どうしは独立）を先に全部進め，その後で，管の番号の順に流束を容積と気筒へ配る
            if let Some((i, error)) = self.pipes_all(PipeWork::Stage(s, dt)) {
                return Err(self.abort_all(SystemError::Pipe { pipe: i, error }));
            }
            for i in 0..self.pipes.len() {
                // 損失の内訳：大気につないだ管端の面の流束を積む（外へ出る向きが正．S-29 の手順 3 の 7）
                if let Some(l) = self.loss.as_mut() {
                    for &(pi, left, e_out) in l.chem.iter().filter(|x| x.0 == i) {
                        let (f, area) = self.pipes[pi].end_flux_value(left);
                        let sgn = if left { -area } else { area };
                        let m_out = sgn * f.m;
                        l.acc[4] += wgt * dt * sgn * f.e; // E-A20 の正味の流出
                        l.acc[5] += wgt * dt * sgn * f.y[1]; // E-A21
                        // 流出は端のセルの気体．流入は大気（空気なら 0．一般には容器の組成から）
                        let e_chem = if m_out >= 0.0 { e_out } else { l.chem_in(&self.pipes[pi], left, self.real.as_ref()) };
                        l.acc[6] += wgt * dt * m_out * e_chem; // E-A22
                    }
                }
                // インタークーラの入口と出口の面の積算（E-IC01．S-23 の手順 3）：面の質量流量（管の向きが正）と，端のセルの温度
                if let Some(c) = self.ic.as_mut().filter(|c| c.p.pipe == i) {
                    let p = &self.pipes[i];
                    for (side, o) in [(true, 0), (false, 3)] {
                        let (f, area) = p.end_flux_value(side);
                        let m = f.m * area;
                        let t = p.temperature(if side { 0 } else { p.n() - 1 });
                        c.acc[o] += wgt * dt * m * t;
                        c.acc[o + 1] += wgt * dt * m;
                        c.acc[o + 2] += wgt * dt * m.abs();
                    }
                    c.acc[6] += wgt * dt * (self.vols[c.p.tank_in].st.p - self.vols[c.p.tank_out].st.p);
                    c.acc[7] += wgt * dt;
                }
                // 排気の温度の平均の積算（E-N01．S-16 の手順 1，2）：測る端の面の質量流量（管の向きが正）と，端のセルの温度
                if let Some(x) = self.ex_limit.filter(|x| x.pipe == i || x.pipe2 == Some(i)) {
                    let p = &self.pipes[i];
                    let (f, area) = p.end_flux_value(x.left);
                    let m = f.m * area;
                    let t = p.temperature(if x.left { 0 } else { p.n() - 1 });
                    self.ex_acc[0] += wgt * dt * m * t;
                    self.ex_acc[1] += wgt * dt * m;
                    self.ex_acc[2] += wgt * dt * m.abs();
                }
                // EGR の弁を通る質量流量の積算（E-EG01 の分子．その端から管の外へ出る向きが正）
                if let Some(x) = self.egr_probe.filter(|x| x.pipe == i) {
                    let (f, area) = self.pipes[i].end_flux_value(x.left);
                    self.egr_acc[0] += wgt * dt * if x.left { -area * f.m } else { area * f.m };
                }
                // (c) 管端の流束を，向きを反転して容積に足す（E-V01〜E-V03．容積へ入る向きが正）
                for side in 0..2 {
                    // 1 次元のスクロール（S-26 の手順 4 の 2）：管の右の端の面の流束を，そのままタービンの出口の容積へ（仕事率は turbo で引いた）
                    let vol = match self.links[i][side] {
                        Link::Volume { index, .. } => Some(index),
                        Link::Turbine { index } => Some(self.turbs[index].t.outlet),
                        _ => None,
                    };
                    if let Some(index) = vol {
                        let (f, area) = self.pipes[i].end_flux_value(side == 0);
                        let sgn = if side == 0 { -area } else { area };
                        let k = &mut self.vols[index].k;
                        k[0] += sgn * f.m; // E-V01
                        k[1] += sgn * f.e; // E-V02
                        for j in 0..NY {
                            k[2 + j] += sgn * f.y[j]; // E-V03
                        }
                    }
                    if let Link::Cylinder { index, intake } = self.links[i][side] {
                        // 弁を通る流束を筒内に足す（E-Z01，E-Z03，E-Z05．1 ゾーン．2 ゾーンで弁が開けば混ぜてある）
                        let (f, area) = self.pipes[i].end_flux_value(side == 0);
                        let sgn = if side == 0 { -area } else { area };
                        let c = &mut self.cyls[index];
                        c.k[MU] += sgn * f.m; // E-Z01
                        c.k[UU] += sgn * f.e; // E-Z03
                        for j in 0..NY {
                            c.k[YU + j] += sgn * f.y[j]; // E-Z05
                        }
                        c.acc.hv += wgt * dt * sgn * f.e;
                        let w = wgt * dt * sgn;
                        if intake {
                            self.egr_acc[1] += w * f.m; // E-EG01 の分母
                            c.acc.m_intake += w * f.m;
                            c.acc.m_a_in += w * f.y[0]; // E-I05 の分母
                            c.acc.back_in += (-w * f.m).max(0.0);
                        } else {
                            // 筒内から出る向きを正に（E-I04）
                            c.acc.m_sc -= w * f.y[0];
                            c.acc.ex_fuel -= w * (f.y[1] + f.y[3]);
                            c.acc.ex_air -= w * (f.y[0] + f.y[2]);
                        }
                    }
                }
            }
            crate::probe::at(crate::probe::CYL_RATE);
            for c in self.cyls.iter_mut() {
                for j in 0..NQC {
                    c.q[j] = a * c.q0[j] + b * (c.q[j] + dt * c.k[j]);
                }
            }
            for rt in self.sens.iter_mut() {
                rt.ip = a * rt.ip0 + b * (rt.ip + dt * rt.k);
            }
            // 回転の状態量も同じ係数で（S-14 の手順 1．E-D01〜E-D03，E-D08）．回転数が一定なら ω と I_T は変えない（丸めで ω が動かないように）
            let n_rot = if self.engine.is_some_and(|e| e.dynamics.is_some_and(|d| !matches!(d.dyno, Dyno::Fixed))) { 3 } else { 1 };
            for j in 0..n_rot {
                self.rot[j] = a * self.rot0[j] + b * (self.rot[j] + dt * self.rot_k[j]);
            }
            // (d) 容積を管と同じ係数で更新する
            for v in self.vols.iter_mut() {
                for j in 0..NQ {
                    v.q[j] = a * v.q0[j] + b * (v.q[j] + dt * v.k[j]);
                }
            }
            // コンプレッサの流量も同じ係数で（E-C05．S-20 の手順 5）
            for c in self.comps.iter_mut() {
                c.mdot = a * c.m0 + b * (c.mdot + dt * c.k);
            }
            // 過給機の軸も同じ係数で（E-S01）．負になったら 0（逆に回らない拘束．回数を記録する．S-22 の手順 1 の 4）
            for sh in self.shafts.iter_mut() {
                sh.omega = a * sh.w0 + b * (sh.omega + dt * sh.k);
                if sh.omega < 0.0 {
                    sh.omega = 0.0;
                    sh.clamps += 1;
                }
            }
        }
        crate::probe::at(crate::probe::VOLUMES);
        if let Err(i) = self.volume_states() {
            let name = self.vols[i].cfg.name.clone();
            return Err(self.abort_all(SystemError::Volume { name, time: self.t }));
        }
        // ステップの終わりの記録（積まない．`dt` が正なのは「管の原始変数がある」印．作った時点の呼び出しは 0）
        if let Err(e) = self.turbo(false, 0.0, dt) {
            let t = self.t;
            return Err(self.abort_all(e.at(t)));
        }
        if let Err(i) = self.cylinder_states(self.rot[0], self.rot[1]) {
            let name = self.cyls[i].cfg.name.clone();
            return Err(self.abort_all(SystemError::Cylinder { name, time: self.t }));
        }
        crate::probe::at(crate::probe::REACT);
        // 反応の段（S-04 の手順 4．容積は E-R11，E-R12．気筒の既燃部は E-R10．S-09 の手順 5）
        if self.reactions {
            if let Err(i) = self.react_volumes(dt) {
                let name = self.vols[i].cfg.name.clone();
                return Err(self.abort_all(SystemError::Volume { name, time: self.t }));
            }
            if let Some(rg) = self.real.clone() {
                let mut made = [0.0; 2];
                for i in 0..self.cyls.len() {
                    match self.cyls[i].react(dt, &rg) {
                        Ok(d) => {
                            made[0] += d[0];
                            made[1] += d[1];
                        }
                        Err(_) => {
                            let name = self.cyls[i].cfg.name.clone();
                            return Err(self.abort_all(SystemError::Cylinder { name, time: self.t }));
                        }
                    }
                }
                self.produced[0] += made[0];
                self.produced[1] += made[1];
            }
        }
        // 燃焼で移った CO（Ŷ の分）
        for c in self.cyls.iter_mut() {
            self.produced[0] += c.made[0];
            self.produced[1] += c.made[1];
            c.made = [0.0; 2];
        }
        // 失敗しうる部分を全部の管で済ませてから，時刻を進める（途中で止めても，どの管も時刻が進んでいない）
        if let Some((i, error)) = self.pipes_all(PipeWork::React(dt)) {
            return Err(self.abort_all(SystemError::Pipe { pipe: i, error }));
        }
        for p in self.pipes.iter_mut() {
            p.advance(dt);
        }
        crate::probe::at(crate::probe::RECORD);
        self.t += dt;
        self.steps += 1;
        let _ = omega;
        for rt in self.sens.iter_mut() {
            rt.st.ip = rt.ip;
            rt.st.phi_s = rt.probe.cfg.phi_from_current(rt.ip);
        }
        // インタークーラの前後のタンクの圧力の脈動（S-23 の手順 4．ステップの終わりの値）
        if let Some(c) = self.ic.as_mut() {
            for (k, v) in [c.p.tank_in, c.p.tank_out].into_iter().enumerate() {
                let p = self.vols[v].st.p;
                c.pmin[k] = c.pmin[k].min(p);
                c.pmax[k] = c.pmax[k].max(p);
            }
        }
        self.cycle_records(theta_start, self.rot[0], dt);
        self.split_track(dt);
        // 系のサイクルの区切り（θ0 + 4πk）
        if let Some(en) = self.engine {
            if self.rot[0] >= self.ex_next - 1e-6 * en.dtheta_max {
                // そのサイクルの目標の当量比（E-N05 の φ_t．排気の温度の制限の更新の前の値）
                let phi_t_cycle = if self.ex_limit.is_some() { self.phi_t } else { self.cyls.first().and_then(|c| c.cfg.injection).and_then(|i| i.phi_target).unwrap_or(f64::NAN) };
                // 排気の温度の制限：目標の当量比を更新する（E-N02．S-16 の手順 3）
                if let Some(x) = self.ex_limit {
                    let t_ex = exhaust_mean(self.ex_acc[0], self.ex_acc[1], self.ex_acc[2]);
                    self.phi_t = phi_target_update(&x, self.phi_t, t_ex);
                    if self.ex_series.len() == crate::cylinder::N_REC {
                        self.ex_series.pop_front();
                    }
                    self.ex_series.push_back(ExhaustRecord { t_ex, phi_t: self.phi_t });
                    self.ex_acc = [0.0; 3];
                }
                // EGR 率（E-EG01．S-17 の手順 4）：分母が正でなければ「無い」
                if self.egr_probe.is_some() {
                    let [m_egr, m_in] = self.egr_acc;
                    let x_egr = (m_in > 0.0 && m_in.is_finite() && m_egr.is_finite()).then(|| m_egr / m_in); // E-EG01
                    if self.egr_series.len() == crate::cylinder::N_REC {
                        self.egr_series.pop_front();
                    }
                    self.egr_series.push_back(EgrRecord { x_egr, m_egr, m_in });
                    self.egr_acc = [0.0; 2];
                }
                // A/F センサの 1 サイクルの平均（S-18 の手順 7．「無い」時間があったサイクルは平均も「無い」）
                for rt in self.sens.iter_mut() {
                    let phi_mean = (!rt.none && rt.acc[2] > 0.0).then(|| rt.acc[0] / rt.acc[2]);
                    if rt.series.len() == crate::cylinder::N_REC {
                        rt.series.pop_front();
                    }
                    rt.series.push_back(crate::sensor::SensorRecord { phi_mean, ip_mean: rt.acc[1] / rt.acc[2] });
                    rt.acc = [0.0; 3];
                    rt.none = false;
                }
                // 過給圧の制御（E-B01，E-B02．S-22 の手順 2）
                if let Some(bc) = self.boost.as_mut() {
                    let p_boost = bc.acc[0] / bc.acc[1]; // E-B01
                    let mut a = self.valves[bc.c.valve].area;
                    if let Some(v2) = bc.c.valve2 {
                        a += self.valves[v2].area;
                    }
                    if bc.c.on {
                        if bc.integ.is_nan() {
                            bc.integ = a;
                        }
                        // スロットルの開口の比（区切りの時点の値．管端が無ければ 1）
                        let psi = bc.c.throttle.map_or(1.0, |(p, left)| match &self.links[p][if left { 0 } else { 1 }] {
                            Link::Volume { psi, .. } => *psi,
                            Link::Fixed(e) => e.psi,
                            _ => 1.0,
                        });
                        bc.integ = crate::turbo::wastegate_update(bc.integ, &bc.c, p_boost, psi); // E-B02
                        a = crate::turbo::wastegate_area(bc.integ, &bc.c, p_boost, psi); // E-B03
                        match bc.c.valve2 {
                            // twin-scroll：2 つを同じ面積で（S-24 の手順 7 の 2）
                            Some(v2) => {
                                self.valves[bc.c.valve].area = 0.5 * a;
                                self.valves[v2].area = 0.5 * a;
                            }
                            None => self.valves[bc.c.valve].area = a,
                        }
                    }
                    let omega = self.shafts.first().map_or(f64::NAN, |s| s.omega);
                    if bc.series.len() == crate::cylinder::N_REC {
                        bc.series.pop_front();
                    }
                    bc.series.push_back(crate::turbo::BoostRecord { p_boost, a_wg: a, omega });
                    bc.acc = [0.0; 2];
                }
                // twin-scroll の干渉の記録（S-24 の手順 6）
                for t in self.turbs.iter_mut().filter(|t| t.t.inlet2.is_some()) {
                    if t.series.len() == crate::cylinder::N_REC {
                        t.series.pop_front();
                    }
                    t.series.push_back(crate::turbo::TwinRecord { rev: [t.acc[0], t.acc[1]], fwd: [t.acc[2], t.acc[3]] });
                    t.acc = [0.0; 4];
                }
                // インタークーラの記録（E-IC01．S-23 の手順 3，4）
                if let Some(c) = self.ic.as_mut() {
                    let t_in = exhaust_mean(c.acc[0], c.acc[1], c.acc[2]);
                    let t_out = exhaust_mean(c.acc[3], c.acc[4], c.acc[5]);
                    let rec = crate::turbo::IcRecord { eps: crate::turbo::ic_efficiency(t_in, t_out, c.p.tw), t_in, t_out, dp_in: c.pmax[0] - c.pmin[0], dp_out: c.pmax[1] - c.pmin[1], dp_core: c.acc[6] / c.acc[7] }; // E-IC01
                    if c.series.len() == crate::cylinder::N_REC {
                        c.series.pop_front();
                    }
                    c.series.push_back(rec);
                    c.acc = [0.0; 8];
                    c.pmin = [f64::INFINITY; 2];
                    c.pmax = [f64::NEG_INFINITY; 2];
                }
                // 損失の内訳（S-29 の手順 4）
                self.loss_cycle();
                // 燃料の制御の更新（E-N05〜E-N08．S-19 の手順 3〜6）
                if let Some(f) = self.fuel.as_mut() {
                    let phi_s = if f.cfg.uses_sensor() { self.sens[f.cfg.sensor].series.back().and_then(|r| r.phi_mean) } else { None };
                    f.cycle_update(phi_t_cycle, phi_s);
                }
                self.ex_next += crate::engine::CYCLE;
            }
        }
        crate::probe::at(crate::probe::OUTSIDE);
        Ok(dt)
    }

    /// 燃料の制御の記録（古い順．S-19 の手順 5）．制御が無ければ空．
    pub fn fuel_series(&self) -> impl Iterator<Item = &crate::fuel::FuelRecord> {
        self.fuel.iter().flat_map(|f| f.series.iter())
    }
    /// 今の共通の補正と気筒ごとの補正（S-19）．制御が無ければ None．
    pub fn fuel_corrections(&self) -> Option<(f64, &[f64])> {
        self.fuel.as_ref().map(|f| (f.c_com, f.c.as_slice()))
    }

    /// コンプレッサと容積の間の弁（S-20 の手順 3〜8）：今の容積の状態から，コンプレッサの瞬時の値と流量の右辺（E-C05）を求める．
    /// `add` なら，流れを容積の右辺に足し，動力と逆流の時間を段の重みで積む．求まらないコンプレッサの番号を返す．
    fn turbo(&mut self, add: bool, wgt: f64, dt: f64) -> Result<(), TurboFail> {
        use crate::turbo::{flow_coeff, head_coeff, pressure_ratio, tip_speed, valve_flow};
        // 軸の角速度（その段の値）をコンプレッサとタービンに渡す（S-22 の手順 1 の 3）
        for s in &self.shafts {
            self.comps[s.s.compressor].c.omega = s.omega;
            self.turbs[s.s.turbine].t.omega = s.omega;
        }
        for i in 0..self.comps.len() {
            let rt = &mut self.comps[i];
            let (ci, co) = (rt.c.inlet, rt.c.outlet);
            let (si, so) = (self.vols[ci].st, self.vols[co].st);
            let cfg = rt.c.cfg;
            let u = tip_speed(cfg.d_c, rt.c.omega); // E-C09
            let m = rt.mdot;
            if !m.is_finite() {
                return Err(TurboFail::Compressor(i));
            }
            let phi = flow_coeff(m, si.rho, cfg.d_c, u); // E-C10
            let psi = head_coeff(phi, &cfg); // E-C11
            let head = psi * 0.5 * u * u; // E-C06
            let pi = match &self.real {
                None => pressure_ratio(head, si.t, &self.gas, None),
                Some(rg) => crate::turbo::inlet_moles(rg, si.t, si.rho, &si.y, &mut rt.warm).and_then(|(n, nf)| pressure_ratio(head, si.t, &self.gas, Some((rg, &n, nf)))),
            }
            .map_err(|_| TurboFail::Compressor(i))?; // E-C03
            rt.k = (si.p * pi - so.p) * cfg.a_c / cfg.l_c; // E-C05
            let power = m.abs() * cfg.sigma * u * u; // E-C08
            let th = (si.t / cfg.t_ref).sqrt();
            let torque = crate::turbo::compressor_torque(&cfg, m, rt.c.omega);
            rt.st = crate::turbo::CompressorState { mdot: m, phi, psi, pi, eta: psi / (2.0 * cfg.sigma), power, mdot_corr: m * th / (si.p / cfg.p_ref), n_corr: rt.c.omega / th, u, torque }; // E-C01，E-C02，E-C04
            if add {
                // 風上の容積から |ṁ| h_up を引き，風下の容積へ |ṁ|(h_up + σU²) を足す（E-C07）．差は動力 P_c（E-C08）．ṁ → 0 で両方とも 0 へ連続
                let (up, dn, st_up) = if m >= 0.0 { (ci, co, si) } else { (co, ci, so) };
                let am = m.abs();
                let (e_in, e_out) = crate::turbo::energy_flows(m, si.h, so.h, cfg.sigma, u); // E-C07
                self.vols[ci].k[1] += e_in;
                self.vols[co].k[1] += e_out;
                let ku = &mut self.vols[up].k;
                ku[0] -= am;
                for j in 0..NY {
                    ku[2 + j] -= am * st_up.y[j];
                }
                let kd = &mut self.vols[dn].k;
                kd[0] += am;
                for j in 0..NY {
                    kd[2 + j] += am * st_up.y[j];
                }
                self.comp_work += wgt * dt * power;
                if m < 0.0 {
                    self.comps[i].rev += wgt * dt;
                }
            }
        }
        // タービン（S-21 の手順 2〜5．twin-scroll は S-24）
        for i in 0..self.turbs.len() {
            use crate::turbo::{isentropic_drop, turbine_efficiency, turbine_energy, turbine_flow, Side};
            if self.turbs[i].t.inlet2.is_some() {
                self.twin_turbine(i, add, wgt, dt)?;
                continue;
            }
            if let Some(pipe) = self.turbs[i].scroll {
                // 作った時点（最初のステップの前）は管の原始変数がまだ無い（`begin_step` で求める）ので，状態は最初の段で求める
                if dt > 0.0 {
                    self.scroll_turbine(i, pipe, add, wgt, dt)?;
                }
                continue;
            }
            let rt = &mut self.turbs[i];
            let (ci, co) = (rt.t.inlet, rt.t.outlet);
            let (si, so) = (self.vols[ci].st, self.vols[co].st);
            let cfg = rt.t.cfg;
            let side = |s: &VolumeState| Side { p: s.p, t: s.t, r: s.r, gamma: s.gamma };
            let (m, pm) = turbine_flow(&cfg, side(&si), side(&so)).ok_or(TurboFail::Turbine(i))?; // E-T07，E-T10
            let dh = match &self.real {
                None => isentropic_drop(si.t, si.p, so.p, &self.gas, None),
                Some(rg) => crate::turbo::inlet_moles(rg, si.t, si.rho, &si.y, &mut rt.warm).and_then(|(n, nf)| isentropic_drop(si.t, si.p, so.p, &self.gas, Some((rg, &n, nf)))),
            }
            .map_err(|_| TurboFail::Turbine(i))?; // E-T03
            let u = 0.5 * cfg.d_t * rt.t.omega; // E-T05
            let (nu, eta) = turbine_efficiency(&cfg, u, dh); // E-T04，E-T06
            let power = if m > 0.0 { eta * m * dh } else { 0.0 }; // E-T08
            if !(m.is_finite() && power.is_finite()) {
                return Err(TurboFail::Turbine(i));
            }
            let torque = crate::turbo::turbine_torque(&cfg, rt.t.omega, m, dh);
            rt.st = crate::turbo::TurbineState { mdot: m, p_m: pm, pi_t: si.p / so.p, n_corr: rt.t.omega / (si.t / cfg.t_ref).sqrt(), u, dh_s: dh, nu, eta, power, torque, twin: None }; // E-T01，E-T02
            if add {
                let (e_in, e_out) = turbine_energy(m, si.h, so.h, power); // E-T09
                let y_up = if m >= 0.0 { si.y } else { so.y };
                let (ki, ko) = (ci, co);
                self.vols[ki].k[0] -= m;
                self.vols[ki].k[1] += e_in;
                self.vols[ko].k[0] += m;
                self.vols[ko].k[1] += e_out;
                for j in 0..NY {
                    self.vols[ki].k[2 + j] -= m * y_up[j];
                    self.vols[ko].k[2 + j] += m * y_up[j];
                }
                self.turb_work += wgt * dt * power;
            }
        }
        // 軸の右辺（E-S01．S-22 の手順 1 の 3，4）
        for s in self.shafts.iter_mut() {
            let (tc, tt) = (self.comps[s.s.compressor].st, self.turbs[s.s.turbine].st);
            s.k = crate::turbo::shaft_rate(&s.s, s.omega, tt.torque, tc.torque); // E-S01
            if add {
                self.shaft_work += wgt * dt * s.s.i_tc * s.k * s.omega;
            }
        }
        // 過給圧の積算（E-B01）
        if add {
            if let Some(b) = self.boost.as_mut() {
                b.acc[0] += wgt * dt * self.vols[b.c.volume].st.p;
                b.acc[1] += wgt * dt;
            }
        }
        if add {
            for v in &self.valves {
                let (sa, sb) = (self.vols[v.a].st, self.vols[v.b].st);
                let side = |s: &VolumeState| crate::turbo::Side { p: s.p, t: s.t, r: s.r, gamma: s.gamma };
                let m = valve_flow(v.area, side(&sa), side(&sb)); // E-O01，E-O02
                let (up, dn, st_up) = if m >= 0.0 { (v.a, v.b, sa) } else { (v.b, v.a, sb) };
                let am = m.abs();
                let ku = &mut self.vols[up].k;
                ku[0] -= am;
                ku[1] -= am * st_up.h;
                for j in 0..NY {
                    ku[2 + j] -= am * st_up.y[j];
                }
                let kd = &mut self.vols[dn].k;
                kd[0] += am;
                kd[1] += am * st_up.h;
                for j in 0..NY {
                    kd[2 + j] += am * st_up.y[j];
                }
            }
        }
        Ok(())
    }
    /// 過給機の軸の角速度 [rad/s]，運動エネルギー $\tfrac12 I_{tc}\omega_{tc}^2$ [J]，負になって 0 にした回数（S-22）．
    pub fn shaft_state(&self, i: usize) -> (f64, f64, usize) {
        let s = &self.shafts[i];
        (s.omega, 0.5 * s.s.i_tc * s.omega * s.omega, s.clamps)
    }
    /// 軸が受け取った仕事の積算 $\int I_{tc}\,\dot\omega_{tc}\,\omega_{tc}\,dt = \int(\eta_m P_t - P_c)\,dt$ [J]（全部の軸の和．保存の検査）．
    pub fn shaft_work(&self) -> f64 {
        self.shaft_work
    }
    /// 過給圧の制御の記録（古い順）．制御が無ければ空．
    pub fn boost_series(&self) -> impl Iterator<Item = &crate::turbo::BoostRecord> {
        self.boost.iter().flat_map(|b| b.series.iter())
    }
    /// インタークーラの記録（古い順）．無ければ空．
    pub fn ic_series(&self) -> impl Iterator<Item = &crate::turbo::IcRecord> {
        self.ic.iter().flat_map(|c| c.series.iter())
    }
    /// インタークーラの積算の今の値（入口の面の ∫ṁT，∫ṁ，∫|ṁ|，出口の面の同じ 3 つ，∫Δp dt，∫dt．E-IC01 の定義どおりの検査）．
    pub fn ic_acc(&self) -> Option<[f64; 8]> {
        self.ic.as_ref().map(|c| c.acc)
    }
    /// 再循環弁の状態（S-25）：開いているか，今の流量（出口の容積 → 入口の容積が正）[kg/s]，開いた回数，閉じた回数．無ければ None．
    pub fn recirc_state(&self) -> Option<(bool, f64, usize, usize)> {
        let r = self.recirc.as_ref()?;
        let v = self.valves[r.c.valve];
        let side = |s: &VolumeState| crate::turbo::Side { p: s.p, t: s.t, r: s.r, gamma: s.gamma };
        let m = crate::turbo::valve_flow(v.area, side(&self.vols[v.a].st), side(&self.vols[v.b].st)); // E-TH03
        Some((r.open, m, r.n[0], r.n[1]))
    }
    /// 過給圧の制御の積分の状態 $A_I$（E-B02．制御が無いか，まだ 1 回も更新していなければ None）．
    pub fn boost_integral(&self) -> Option<f64> {
        self.boost.as_ref().map(|b| b.integ).filter(|x| !x.is_nan())
    }
    /// 過給圧の制御の設定（無ければ None）．
    pub fn boost_control(&self) -> Option<crate::turbo::BoostControl> {
        self.boost.as_ref().map(|b| b.c)
    }
    /// 容積の間の弁の今の面積．
    pub fn valve_area(&self, i: usize) -> f64 {
        self.valves[i].area
    }
    /// twin-scroll の干渉の記録（古い順．S-24 の手順 6）．
    pub fn twin_series(&self, i: usize) -> impl Iterator<Item = &crate::turbo::TwinRecord> {
        self.turbs[i].series.iter()
    }

    /// 1 次元のスクロールのタービン（S-26 の手順 2〜6）：管 `pipe` の右の端を，スクロールの出口の絞りと翼車の絞りの直列でタービンの出口の容積へつなぐ管端の問題として解く．
    /// `add` なら，その解を管の次の段の右辺の流束にし（管の `set_end_override`），出口の容積から仕事率を引く（面の流束は管を進めた後に容積へ足す）．
    fn scroll_turbine(&mut self, i: usize, pipe: usize, add: bool, wgt: f64, dt: f64) -> Result<(), TurboFail> {
        use crate::turbo::{isentropic_drop, turbine_efficiency, turbine_flow, Side};
        let co = self.turbs[i].t.outlet;
        let so = self.vols[co].st;
        let cfg = self.turbs[i].t.cfg;
        let out = Side { p: so.p, t: so.t, r: so.r, gamma: so.gamma };
        let a_end = self.pipes[pipe].end_flux_value(false).1;
        // 絞りを通る流束（端へ向かう向きが正）：流出は管端のよどみの状態（凍結した γ，R．Q-05）から $p_4$ へ，流入は出口の容積から管端の静圧へ（E-T07，E-T10）．
        // $p_4$ は `e.p0`（超音速の流出の枝は `e.p0` を 0 にして通せる流束の上限を見る）．翼車の側が求まらなければ NaN（管端の解き方が誤りを返す）
        let th = |gas: &crate::Gas, _gv: &crate::Gas, e: &EndConfig, rho_b: f64, u_b: f64, p_b: f64, outflow: bool| -> f64 {
            let o = Side { p: e.p0, ..out };
            let inl = if outflow {
                let (p0, t0) = crate::end::stagnation(gas, rho_b, u_b, p_b);
                Side { p: p0, t: t0, r: gas.r, gamma: gas.gamma }
            } else {
                Side { p: p_b, t: so.t, r: gas.r, gamma: gas.gamma }
            };
            match turbine_flow(&cfg, inl, o) {
                Some((m, _)) => m / a_end,
                None => f64::NAN,
            }
        };
        let p = &self.pipes[pipe];
        // 逆流の容器は出口の容積の今の状態（段では `connect` が同じ値を管に渡している）
        let ec = EndConfig { psi: 1.0, p0: so.p, t0: so.t, y0: so.y };
        let r = p.end_trial_gen(false, &ec, so.gamma, so.r, so.h, &th).map_err(|_| TurboFail::Turbine(i))?;
        // 解いた管端の状態から，よどみの状態，流量（面の流束そのもの），中間の圧力
        let (gas, t_cell, rho_cell) = p.end_gas(false);
        let (rho_b, u_b, p_b) = (r.bnd.rho, r.bnd.u, r.bnd.p);
        let m = r.flux.m * a_end;
        let (p0b, t0b) = if u_b > 0.0 { crate::end::stagnation(&gas, rho_b, u_b, p_b) } else { (p_b, t_cell) };
        let pm = if m > 0.0 {
            turbine_flow(&cfg, Side { p: p0b, t: t0b, r: gas.r, gamma: gas.gamma }, out).map(|x| x.1)
        } else {
            turbine_flow(&cfg, Side { p: p_b, t: so.t, r: gas.r, gamma: gas.gamma }, out).map(|x| x.1)
        }
        .ok_or(TurboFail::Turbine(i))?;
        let y_cell = p.prim(p.n() - 1).y;
        let rt = &mut self.turbs[i];
        // 落差（E-T03）：端のよどみの状態から $p_4$ まで，端のセルの組成を凍結（S-26 の手順 3）．逆流では 0
        let dh = if m > 0.0 {
            match &self.real {
                None => isentropic_drop(t0b, p0b, so.p, &self.gas, None),
                Some(rg) => crate::turbo::inlet_moles(rg, t_cell, rho_cell, &y_cell, &mut rt.warm).and_then(|(n, nf)| isentropic_drop(t0b, p0b, so.p, &self.gas, Some((rg, &n, nf)))),
            }
            .map_err(|_| TurboFail::Turbine(i))?
        } else {
            0.0
        };
        let u = 0.5 * cfg.d_t * rt.t.omega; // E-T05
        let (nu, eta) = turbine_efficiency(&cfg, u, dh); // E-T04，E-T06
        let power = if m > 0.0 { eta * m * dh } else { 0.0 }; // E-T08
        if !(m.is_finite() && power.is_finite()) {
            return Err(TurboFail::Turbine(i));
        }
        let torque = crate::turbo::turbine_torque(&cfg, rt.t.omega, m, dh);
        rt.st = crate::turbo::TurbineState { mdot: m, p_m: pm, pi_t: p0b / so.p, n_corr: rt.t.omega / (t0b / cfg.t_ref).sqrt(), u, dh_s: dh, nu, eta, power, torque, twin: None }; // E-T01，E-T02
        if add {
            self.pipes[pipe].set_end_override(false, r);
            // 出口の容積は，管端の面の流束（管を進めた後に足す）から仕事率を引く（E-T09 の $h_{03}$ を面の比全 enthalpy と読む．S-26 の手順 4 の 2）
            self.vols[co].k[1] -= power;
            self.turb_work += wgt * dt * power;
        }
        Ok(())
    }

    /// twin-scroll のタービン（S-24 の手順 2〜6）．
    fn twin_turbine(&mut self, i: usize, add: bool, wgt: f64, dt: f64) -> Result<(), TurboFail> {
        use crate::turbo::{isentropic_drop, twin_eval, ScrollIn, Side};
        let (c1, c2, co) = (self.turbs[i].t.inlet, self.turbs[i].t.inlet2.expect("twin-scroll"), self.turbs[i].t.outlet);
        let (v1, v2, vo) = (self.vols[c1].st, self.vols[c2].st, self.vols[co].st);
        let real = self.real.clone();
        let gas = self.gas;
        let rt = &mut self.turbs[i];
        let scroll = |v: &VolumeState, w: &mut Warm| -> Result<ScrollIn, TurboFail> {
            let (n, nf) = match &real {
                Some(rg) => crate::turbo::inlet_moles(rg, v.t, v.rho, &v.y, w).map_err(|_| TurboFail::Turbine(i))?,
                None => ([0.0; crate::thermo::NS], 0.0),
            };
            Ok(ScrollIn { side: Side { p: v.p, t: v.t, r: v.r, gamma: v.gamma }, h: v.h, y: v.y, n, nf })
        };
        let [w2a, w2b] = &mut rt.warm2;
        let s1 = scroll(&v1, &mut rt.warm)?;
        let s2 = scroll(&v2, w2a)?;
        let so = scroll(&vo, w2b)?;
        if rt.cs.t == 0.0 {
            // 初めの共通の空間はスクロール 1 の入口の状態
            rt.cs = crate::turbo::CommonSpace { h: s1.h, t: v1.t, y: s1.y, n: s1.n, nf: s1.nf };
        }
        let cfg = rt.t.cfg;
        let temp = |h: f64, n: &[f64; crate::thermo::NS], nf: f64| match &real {
            Some(rg) => crate::turbo::frozen_temperature(rg, n, nf, h),
            None => Ok(h / gas.cp()),
        };
        let drop = |s: &ScrollIn| match &real {
            Some(rg) => isentropic_drop(s.side.t, s.side.p, vo.p, &gas, Some((rg, &s.n, s.nf))),
            None => isentropic_drop(s.side.t, s.side.p, vo.p, &gas, None),
        };
        let ev = twin_eval(&cfg, rt.t.omega, [&s1, &s2, &so], &rt.cs, temp, drop).map_err(|_| TurboFail::Turbine(i))?;
        if !(ev.m1.is_finite() && ev.m2.is_finite() && ev.mr.is_finite() && ev.power.is_finite()) {
            return Err(TurboFail::Turbine(i));
        }
        rt.cs = ev.cs;
        let u = 0.5 * cfg.d_t * rt.t.omega;
        rt.st = crate::turbo::TurbineState { mdot: ev.mr, p_m: ev.pm, pi_t: v1.p.max(v2.p) / vo.p, n_corr: rt.t.omega / (v1.t / cfg.t_ref).sqrt(), u, dh_s: ev.dh1.max(ev.dh2), nu: f64::NAN, eta: f64::NAN, power: ev.power, torque: ev.torque, twin: Some(ev) };
        if add {
            rt.acc[0] += wgt * dt * (-ev.m1).max(0.0);
            rt.acc[1] += wgt * dt * (-ev.m2).max(0.0);
            rt.acc[2] += wgt * dt * ev.m1.max(0.0);
            rt.acc[3] += wgt * dt * ev.m2.max(0.0);
            self.turb_work += wgt * dt * ev.power;
            // スクロールの入口の容積（S-24 の手順 5 の 1）：順流は自分の状態で出る，逆流は共通の空間の状態で入る
            for (v, m, s) in [(c1, ev.m1, &s1), (c2, ev.m2, &s2)] {
                let k = &mut self.vols[v].k;
                let (h, y) = if m >= 0.0 { (s.h, s.y) } else { (ev.cs.h, ev.cs.y) };
                k[0] -= m;
                k[1] -= m * h;
                for j in 0..NY {
                    k[2 + j] -= m * y[j];
                }
            }
            // 出口の容積（E-W09．S-24 の手順 5 の 2）
            let k = &mut self.vols[co].k;
            let (h, y, p) = if ev.mr >= 0.0 { (ev.cs.h, ev.cs.y, ev.power) } else { (so.h, so.y, 0.0) };
            k[0] += ev.mr;
            k[1] += ev.mr * h - p;
            for j in 0..NY {
                k[2 + j] += ev.mr * y[j];
            }
        }
        Ok(())
    }

    /// タービンの瞬時の値（S-21 の範囲の 4）．
    pub fn turbine_state(&self, i: usize) -> crate::turbo::TurbineState {
        self.turbs[i].st
    }
    /// タービンの仕事率の積算 $\int P_t\,dt$ [J]（全部のタービンの和．段の重みで積む．S-21 の範囲の 4）．
    pub fn turbine_work(&self) -> f64 {
        self.turb_work
    }
    /// タービンの軸の角速度を変える（次のステップから使う）．0 以上の有限でなければ誤りを返し，何も変えない．
    pub fn set_turbine_speed(&mut self, i: usize, omega: f64) -> Result<(), SystemError> {
        if !(omega >= 0.0 && omega.is_finite()) || i >= self.turbs.len() {
            return Err(SystemError::Config("タービンの角速度は 0 以上の有限"));
        }
        self.turbs[i].t.omega = omega;
        Ok(())
    }
    /// コンプレッサの瞬時の値（S-20 の範囲の 4）．
    pub fn compressor_state(&self, i: usize) -> crate::turbo::CompressorState {
        self.comps[i].st
    }
    /// コンプレッサの逆流（$\dot m_c \lt 0$）の時間の積算 [s]．
    pub fn compressor_reverse_time(&self, i: usize) -> f64 {
        self.comps[i].rev
    }
    /// コンプレッサの動力の積算 $\int P_c\,dt$ [J]（全部のコンプレッサの和．保存の検査）．
    pub fn compressor_work(&self) -> f64 {
        self.comp_work
    }
    /// 過給機の軸の角速度を変える（S-20 の範囲の 2．次のステップから使う）．0 以上の有限でなければ誤りを返し，何も変えない．
    pub fn set_compressor_speed(&mut self, i: usize, omega: f64) -> Result<(), SystemError> {
        if !(omega >= 0.0 && omega.is_finite()) || i >= self.comps.len() {
            return Err(SystemError::Config("コンプレッサの角速度は 0 以上の有限"));
        }
        self.comps[i].c.omega = omega;
        Ok(())
    }
    /// 容積の間の弁の面積を変える（次のステップから使う）．0 以上の有限でなければ誤りを返し，何も変えない．
    pub fn set_valve_area(&mut self, i: usize, area: f64) -> Result<(), SystemError> {
        if !(area >= 0.0 && area.is_finite()) || i >= self.valves.len() {
            return Err(SystemError::Config("弁の面積は 0 以上の有限"));
        }
        self.valves[i].area = area;
        Ok(())
    }

    /// 回転の状態量の右辺（S-14 の手順 1〜4，7）．その段の気筒の状態（`cylinder_states` の後）から．段の重み `wgt` で積算する．
    fn rotation_rates(&mut self, th: f64, w: f64, wgt: f64, dt: f64) {
        let Some(en) = self.engine else { return };
        self.rot_k = [w, 0.0, 0.0]; // E-D01，E-D02
        self.rot_acc[0] += wgt * dt * w;
        let Some(d) = en.dynamics else { return };
        // E-D04：ガス圧，E-D05：往復質量の慣性（dω/dt を左辺へまとめた形．S-14 の手順 2），E-D06：摩擦
        let (mut tg, mut i_eff, mut t_in) = (0.0, d.inertia, 0.0);
        let mut fmep = 0.0;
        let mut vd = 0.0;
        for c in &self.cyls {
            let th_n = th - c.cfg.offset;
            let g = &c.cfg.geom;
            tg += (c.st.p - d.p_cc) * g.dvdth(th_n); // E-D04
            let (x1, x2) = g.piston_derivs(th_n);
            i_eff += d.m_rec * x1 * x1;
            t_in -= d.m_rec * x2 * x1 * w * w; // E-D05（d²x/dt² の ω² の部分）
            let p_max = c.last.map(|r| r.p_max).filter(|x| *x > 0.0).unwrap_or(d.p_cc);
            fmep += d.f0 + d.f1 * p_max + d.f2 * g.stroke * w.abs() / std::f64::consts::PI;
            vd = g.vd();
        }
        let tf = w.signum() * (w != 0.0) as i32 as f64 * vd / (4.0 * std::f64::consts::PI) * fmep; // E-D06（sgn(0) = 0）
        let (tl, di) = match d.dyno {
            Dyno::Speed { rpm, kp, ki } => {
                let err = w - rpm * std::f64::consts::PI / 30.0;
                (kp * err + self.rot[2], ki * err) // E-D07，E-D08
            }
            Dyno::Torque(t) => (t, 0.0),
            Dyno::Fixed => (tg + t_in - tf, 0.0), // 回転数を保つのに要るトルク（dω/dt = 0）
        };
        let dw = if matches!(d.dyno, Dyno::Fixed) { 0.0 } else { (tg + t_in - tf - tl) / i_eff }; // E-D03
        self.rot_k[1] = dw;
        self.rot_k[2] = di;
        // E-A17：軸の仕事 ∮(T_g + T_in − T_f − I_eff dω/dt) dθ（回転が自由なら ∮T_L dθ に等しい）
        self.rot_acc[4] += wgt * dt * (tg + t_in - tf - i_eff * dw) * w;
        self.rot_acc[1] += wgt * dt * tg * w;
        self.rot_acc[2] += wgt * dt * tf * w;
        self.rot_acc[3] += wgt * dt * tl * w;
    }

    /// サイクルの終わりと吸気弁の閉じを見て記録する（S-08 の手順 8．E-Z13）．
    fn cycle_records(&mut self, th0: f64, th1: f64, dt: f64) {
        let Some(en) = self.engine else { return };
        let af_st = self.real.as_ref().map(|g| g.af_st()).unwrap_or(f64::NAN);
        let (rot_acc, t_now) = (self.rot_acc, self.t);
        // サージタンクの密度（ステップの終わり）と，このステップの時間（体積効率の基準のサイクルの平均．S-13 の手順 3 の 2）
        let rho_tank = self.eta_ref.and_then(|e| e.surge).and_then(|i| self.vols.get(i)).map(|v| v.st.rho);
        let rho_atm = self.eta_ref.map(|e| e.rho_atm).unwrap_or(f64::NAN);
        for c in self.cyls.iter_mut() {
            let (a, b) = (th0 - c.cfg.offset, th1 - c.cfg.offset);
            let iv = &c.cfg.intake;
            let phi = iv.phase.value(en.rpm, en.load);
            if let (Some(r), true) = (rho_tank, dt.is_finite()) {
                c.acc.rho_tank_t += r * dt;
                c.acc.t_rec += dt;
            }
            // サイクルは吸気弁の閉じで区切る（S-10 の手順 1．x_b,IVC，点火，燃焼が 1 つの記録に入る）．ステップは閉じの角度でちょうど切ってあるので，
            // 丸めの幅 tol を許して，このステップが閉じの角度を越えたかを見る
            let tol = 1e-6 * en.dtheta_max;
            let d_close = (iv.theta_o + phi + iv.duration - a).rem_euclid(CYCLE);
            if d_close > tol && d_close <= (b - a) + tol {
                let u = c.q[UU];
                let du = u - c.acc.u_start;
                let a = c.acc;
                let rec = CycleRecord {
                    cycle: a.cycle as u64,
                    du,
                    work: a.work,
                    h_valves: a.hv,
                    q_wall: a.q_wall,
                    residual: du - (-a.work + a.hv - a.q_wall),
                    m_ivc: a.m_ivc,
                    xb_ivc: a.xb_ivc,
                    m_intake: a.m_intake,
                    eta_b: a.eta_b,
                    theta_s: a.theta_s,
                    theta_e: a.theta_e,
                    s_l: a.s_l,
                    misfire: a.misfire,
                    p_max: a.p_max,
                    imep: a.work / c.cfg.geom.vd(), // E-A01（S-10 の手順 1）
                    late: a.late,
                    m_inj: a.m_inj,
                    theta_inj_s: a.inj_s,
                    theta_inj_e: a.inj_e,
                    m_sc: a.m_sc, // E-I04
                    m_a_in: a.m_a_in,
                    m_a_ivc: c.q[YU],
                    tr: if a.m_a_in > 0.0 { c.q[YU] / a.m_a_in } else { f64::NAN }, // E-I05
                    phi_ex: af_st * a.ex_fuel / a.ex_air,
                    phi_c: a.phi_c,
                    backflow_in: a.back_in,
                    t_ivc: c.st.t_u,
                    theta_ign: a.theta_ign,
                    ik_e: a.ik_e,
                    knock: a.ik_e >= 1.0,
                    ik_onset: a.ik_onset,
                    theta_50: a.theta_50,
                    knock_stuck: false,
                    eta_v_atm: c.q[YU] / (rho_atm * c.cfg.geom.vd()), // E-A08
                    eta_v_tank: if a.t_rec > 0.0 { c.q[YU] / (a.rho_tank_t / a.t_rec * c.cfg.geom.vd()) } else { f64::NAN },
                    rpm_mean: (rot_acc[0] - a.rot_start[0]) / (t_now - a.t_start) * 30.0 / std::f64::consts::PI,
                    w_gas_torque: rot_acc[1] - a.rot_start[1],
                    w_friction: rot_acc[2] - a.rot_start[2],
                    w_dyno: rot_acc[3] - a.rot_start[3],
                    w_brake: rot_acc[4] - a.rot_start[4],
                };
                let mut rec = rec;
                if let Some(cb) = c.cfg.combustion {
                    // 点火時期の制御（S-12 の手順 4〜6）：記録を閉じる吸気弁の閉じで次のサイクルの点火時期を決める（点火はこの後）
                    if let Some(ctl) = cb.control {
                        rec.knock_stuck = rec.knock && rec.theta_ign >= ctl.th_max - 1e-12;
                        let obs = crate::cylinder::KnockObs { cmd: c.burn.ign_cmd, theta_ign: rec.theta_ign, theta_50: rec.theta_50, ik_e: rec.ik_e, burned: !rec.misfire && !rec.late && rec.eta_b > 0.0 };
                        let cmd = crate::cylinder::ignition_update(&ctl, &mut c.burn.ign, &obs);
                        c.burn.ign_cmd = cmd;
                        if c.burn.phase != 1 && c.burn.phase != 2 {
                            c.burn.ign_next = c.burn.ign_base + cmd;
                        }
                    }
                    // 指標を 0 に戻し，このサイクルの積分を始める（S-12 の手順 1 の 2）
                    c.q[IK] = 0.0;
                    c.burn.ik_active = true;
                    c.burn.ik_stop = f64::NAN;
                }
                c.last = Some(rec);
                if c.series.len() == crate::cylinder::N_REC {
                    c.series.pop_front();
                }
                c.series.push_back(rec);
                let mu = c.q[MU];
                // 次のサイクルの初め：吸気弁が閉じた時点の量（点火の失火の判定と層流燃焼速度にも使う）
                c.acc = crate::cylinder::Acc::start(u, a.cycle + 1, c.q[MU] + c.q[MB], (c.q[YU + 2] + c.q[YU + 3]) / mu); // E-Z13
                c.acc.rot_start = rot_acc;
                c.m_a_last = c.q[YU]; // 噴射量の指令に使う（S-15 の手順 3）
                c.acc.t_start = t_now;
                c.wref = (c.st.p, c.st.v, c.st.t_u); // Woschni の基準（E-Y01）
            }
        }
        let _ = YB;
    }

    fn react_volumes(&mut self, dt: f64) -> Result<(), usize> {
        let Some(rg) = self.real.as_ref() else {
            return Ok(());
        };
        let mut made = [0.0; 2];
        for (i, v) in self.vols.iter_mut().enumerate() {
            let mut y = v.st.y;
            crate::chem::react(rg, v.st.t, v.st.rho, &mut y, dt, &mut v.warm_eq).map_err(|_| i)?; // E-R11，E-R12
            let m = v.q[0];
            made[0] += m * y[4] - v.q[6];
            made[1] += m * y[5] - v.q[7];
            v.q[6] = m * y[4];
            v.q[7] = m * y[5];
        }
        self.produced[0] += made[0];
        self.produced[1] += made[1];
        Ok(())
    }

    /// 時間 `t_span` だけ進める．進んだ時間を返す．
    pub fn step(&mut self, t_span: f64) -> Result<f64, SystemError> {
        let t_end = self.t + t_span;
        let start = self.t;
        while self.t < t_end {
            let rem = t_end - self.t;
            let dt = self.step_once(rem)?;
            if dt >= rem {
                self.t = t_end;
            }
        }
        Ok(self.t - start)
    }
}

fn init_pressure(v: &Volume, gas: &Gas, real: &Option<RealGas>) -> f64 {
    let m = v.q[0];
    let rho = m / v.cfg.volume;
    let e = v.q[1] / m;
    match real {
        None => gas.pressure(rho, e),
        Some(rg) => {
            let y: [f64; NY] = std::array::from_fn(|k| v.q[2 + k] / m);
            let mut w = Warm::default();
            rg.temperature(rho, e, &y, v.st.t, &mut w).map(|(t, pr)| rho * pr.r * t).unwrap_or(f64::NAN)
        }
    }
}

/// 次のずれの推定の窓の境（始まりか終わり）までの気筒のクランク角 [rad]（S-19 の手順 4 の 1）．境までの残りが `tol` より小さければ越えたものとする．
fn win_next(ev: &crate::engine::Valve, en: &Engine, theta_del: f64, th: f64, tol: f64) -> Option<f64> {
    let start = ev.theta_o + ev.phase.value(en.rpm, en.load) + theta_del;
    [0.0, std::f64::consts::PI]
        .iter()
        .map(|b| {
            let d = (start + b - th).rem_euclid(crate::engine::CYCLE);
            if d < tol || d > crate::engine::CYCLE - tol {
                d + crate::engine::CYCLE
            } else {
                d
            }
        })
        .reduce(f64::min)
}

/// コンプレッサかタービンが求まらない（番号）．
enum TurboFail {
    Compressor(usize),
    Turbine(usize),
}

impl TurboFail {
    fn at(self, time: f64) -> SystemError {
        match self {
            TurboFail::Compressor(index) => SystemError::Compressor { index, time },
            TurboFail::Turbine(index) => SystemError::Turbine { index, time },
        }
    }
}

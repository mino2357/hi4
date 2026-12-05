//! 管 1 本の計算（`docs/model/eq-pipe.md` の E-P01〜E-P12．仕様 S-01，S-03）．
//!
//! 状態はセルごとの保存量（単位体積あたり）$\rho$，$\rho u$，$\rho E$，$\rho Y_k$ を量ごとの配列に持つ．
//! 熱物性は，比熱が一定の気体（検証用）か，6 成分と拘束した平衡（S-03）．`step` の中ではヒープを確保しない．

use crate::end::{self, EndConfig, EndFail};
use crate::flux::{hllc, Flux, Prim, Side};
use crate::gas::Gas;
use crate::thermo::{RealGas, Warm};
use crate::wall::{self, Friction, Heat, MonoMass, WallMass};
use crate::{NB, NY};

const NV: usize = 3 + NY;

/// SSP-RK3 の段の係数 $(a, b, w)$：$q \leftarrow a\,q^n + b\,(q + \Delta t\,k)$，$w$ は管端の流束の積算の重み．
/// 管の中で受け付ける，隣の面の断面積の比の上限（S-07 の手順 2）．
pub const MAX_AREA_RATIO: f64 = 1.2;

/// SSP-RK3 の段の係数（下）．
pub const SSP_RK3: [(f64, f64, f64); 3] = [(0.0, 1.0, 1.0 / 6.0), (0.75, 0.25, 1.0 / 6.0), (1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0)];

/// 管の設定．
#[derive(Clone, Debug)]
pub struct PipeConfig {
    /// 比熱が一定の気体（`real` が無いとき）．粘性係数と Prandtl 数は，`real` が無いときの壁の式に使う
    pub gas: Gas,
    /// 6 成分と拘束した平衡（S-03）．`None` なら比熱が一定の気体
    pub real: Option<RealGas>,
    /// セルの幅 $\Delta x_i$ [m]（$N$ 個）
    pub dx: Vec<f64>,
    /// 面の断面積 $A_{i+1/2}$ [m²]（$N+1$ 個．左の端から）
    pub area: Vec<f64>,
    /// セルの水力直径 $D$ [m]（$N$ 個）
    pub diam: Vec<f64>,
    /// CFL 数（E-P12．既定 0.5）
    pub cfl: f64,
    pub friction: Option<Friction>,
    pub heat: Option<Heat>,
    /// 壁の熱容量（E-U01．S-07）．`None` なら壁温は `heat` の値に固定（E-U00）．`heat` が要る
    pub wall_mass: Option<WallMass>,
    /// 触媒の担体の熱容量（E-U02．S-27）．担体の管（`monolith`）にだけ付ける．`heat` が要る（`heat.tw` は初めの担体の温度）
    pub mono_mass: Option<MonoMass>,
    pub left: EndConfig,
    pub right: EndConfig,
    /// 勾配の制限関数（E-P10．既定は MC．S-01）
    pub limiter: Limiter,
    /// 組成の境目の圧力の乱れを抑える double-flux（Q-10 で比べるための選択．既定は使わない．エネルギーを厳密には保存しない）
    pub double_flux: bool,
    /// CO と NO の反応速度（段階 1c．S-04）．6 成分の気体のときだけ効く．既定は切る
    pub reactions: bool,
    /// 触媒の担体の管か（`PipeConfig::monolith` で作ると真．壁の熱容量は付けられない．外部のレビュー 3 の P0-1）
    pub monolith: bool,
}

/// 試作：これから作る管で，面の近似を使うか（既定は使う）．
pub static FACE_APPROX: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(true);

/// 勾配の制限関数．
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Limiter {
    Minmod,
    VanAlbada,
    Mc,
}

impl PipeConfig {
    /// 触媒の担体（S-07）：前面の断面積 `a_front`，開口率 `ofa`，水力直径 `d_h` の管．層流の $(f\,Re) = 14.2$（正方形のセル）．
    pub fn monolith(gas: Gas, n: usize, length: f64, a_front: f64, ofa: f64, d_h: f64) -> Self {
        let mut c = Self::uniform(gas, n, length, d_h);
        c.area = vec![ofa * a_front; n + 1];
        c.friction = Some(Friction { kf: 1.0, f_re: 14.2 });
        c.monolith = true;
        c
    }

    /// 一様な管（断面積と直径が一定，摩擦と熱なし，両端は閉端．比熱が一定の気体）．
    pub fn uniform(gas: Gas, n: usize, length: f64, d: f64) -> Self {
        let a = 0.25 * std::f64::consts::PI * d * d;
        PipeConfig {
            gas,
            real: None,
            dx: vec![length / n as f64; n],
            area: vec![a; n + 1],
            diam: vec![d; n],
            cfl: 0.5,
            friction: None,
            heat: None,
            wall_mass: None,
            mono_mass: None,
            left: EndConfig::closed(),
            right: EndConfig::closed(),
            limiter: Limiter::Mc,
            double_flux: false,
            reactions: false,
            monolith: false,
        }
    }
}

/// 計算を止めた理由（リリースの作成でも返す）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Error {
    /// 密度か圧力が正でないか，有限でない値になったか，温度の逆算が区間の外に出た（状態は段の前に戻してある）
    NonPhysical { cell: usize, time: f64 },
    /// 管端の方程式が解けなかった（`left` は左の端か）
    End { left: bool, fail: EndFail, time: f64 },
    /// 反応の段で，拘束しない平衡か NO の式が解けなかった（状態はステップの前に戻してある）
    Chemistry { cell: usize, time: f64 },
    /// 合流部の反復が求まらなかった（数値の失敗．設定の誤りとは分ける．外部のレビュー 3 の P0-2-3）
    Junction(&'static str),
    /// 源の項が刻みに対して硬すぎる（摩擦の減衰の速さ × 刻み が 1 を超えるか，壁の時定数が刻みの 10 倍より短い．外部のレビュー 3 の P1-5）
    Stiff { cell: usize, time: f64 },
    /// 設定が正しくない
    Config(&'static str),
}

/// 管端の反復の記録（S-02 の「測ること」）．
#[derive(Clone, Copy, Debug, Default)]
pub struct EndStats {
    pub solves: u64,
    pub iters: u64,
    pub max_iters: u32,
    /// 反復の回数の度数：0，1〜2，3〜5，6〜10，11〜20，21〜50
    pub hist: [u64; 6],
    /// 反復がいちばん多かった解：開口の比，$p_b^*/p_0$，区間の端を解にしたか
    pub worst: (f64, f64, bool),
}

/// 熱物性の呼び出しの数（S-03 の「測ること」）．
#[derive(Clone, Copy, Debug, Default)]
pub struct ThermoStats {
    /// セルの温度の逆算の回数と，面の温度の回数
    pub cells: u64,
    pub faces: u64,
    /// 低温の代数の解だけで済んだ面
    pub faces_direct: u64,
    /// 元素の量から作れない CO，NO を縮めた回数
    pub clamped: u64,
}

/// 管端の方程式の解（流束と管端の状態は管の正の向き）．
#[derive(Clone, Copy, Debug)]
pub struct EndResult {
    pub flux: Flux,
    pub bnd: Prim,
    pub p_b: f64,
    pub iters: u32,
    pub p_star: f64,
    pub at_edge: bool,
}

/// 容器の状態（凍結した比熱比と気体定数，比全 enthalpy）．
#[derive(Clone, Copy, Debug)]
struct Vessel {
    gas: Gas,
    h: f64,
}

/// 管端の $u_b = 0$ の圧力の覚え：端の状態（ρ，u，p，γ，R のビット）と，その値．
type PsKey = ([u64; 5], f64);

pub struct Pipe {
    cfg: PipeConfig,
    n: usize,
    vol: Vec<f64>,
    init: [Vec<f64>; NV],
    q: [Vec<f64>; NV],
    q0: [Vec<f64>; NV],
    k: [Vec<f64>; NV],
    w: [Vec<f64>; NV],
    sl: [Vec<f64>; NV],
    f: Vec<Flux>,
    /// double-flux：ステップの初めに凍結した，セルごとの比熱比と内部エネルギーの基準（$e = p/((\gamma^*-1)\rho) + e_0^*$）
    gstar: Vec<f64>,
    e0star: Vec<f64>,
    df_on: bool,
    /// double-flux の面のエネルギーの流束（左のセルの式と，右のセルの式）
    fe_l: Vec<f64>,
    fe_r: Vec<f64>,
    /// double-flux で，ステップの終わりに 6 成分の式に戻したときのエネルギーの変化の積算 [J]
    df_energy: f64,
    /// セルの温度，凍結した比熱比，気体定数，内部エネルギー，平衡の手がかり
    temp: Vec<f64>,
    gam: Vec<f64>,
    rg: Vec<f64>,
    /// 試作（面の近似）：セルの量と，代数の解の組成での量の差（気体定数，内部エネルギー，凍結した比熱）．低温のセルは 0
    dlow: Vec<[f64; 3]>,
    /// 試作：面の近似を使う
    pub face_approx: bool,
    ecell: Vec<f64>,
    warm: Vec<Warm>,
    /// 合流部が求めた管端の解（次の段の右辺で使う）
    end_override: [Option<EndResult>; 2],
    /// 拘束しない平衡（E-R01）の手がかり（反応の段）
    warm_eq: Vec<Warm>,
    /// 反応で生じた CO と NO の質量の積算 [kg]（保存の検査）
    produced: [f64; 2],
    t: f64,
    steps: u64,
    last_dt: f64,
    pb: [f64; 2],
    /// 管端の $u_b = 0$ の圧力の覚え（端の状態の値と比熱比と気体定数が同じなら使い回す．合流部が同じ段で何度も解くため）
    ps_cache: [std::cell::Cell<Option<PsKey>>; 2],
    stopped: Option<Error>,
    stats: EndStats,
    tstats: ThermoStats,
    /// 管端から入った量の積算（質量，運動量（使わない），全エネルギー，成分）
    inflow: [f64; NV],
    inflow0: [f64; NV],
    /// 端ごとの，管へ入った質量，全エネルギー，成分の積算（左，右．S-13 の手順 5．大気の端の出入り）
    end_in: [[f64; NV]; 2],
    end_in0: [[f64; NV]; 2],
    /// 壁から気体へ入った熱の積算 [J]（段の重みで．S-17 の保存の検査）と，ステップの初めの値
    qw_sum: f64,
    qw_sum0: f64,
    /// その段の，壁から気体へ入る熱の和 [W]
    qwall: f64,
    /// 壁温（セルごと．E-U01 の状態），ステップの初めの値，右辺，熱容量，外側の面積（S-07）
    tw: Vec<f64>,
    tw0: Vec<f64>,
    ktw: Vec<f64>,
    cw: Vec<f64>,
    ae: Vec<f64>,
    /// 担体の軸方向のコンダクタンス（面ごと．$N+1$ 個．両端は 0．E-U02．S-27 の手順 2 の 3）
    gs: Vec<f64>,
    /// 外へ出た熱の積算 [J]（E-U01 の $h_e A_e (T_w - T_{amb})$），ステップの初めの値
    qout: f64,
    qout0: f64,
    /// 源の項の硬さ（段 0 の右辺で求める）：摩擦の減衰の速さの最大 [1/s] とそのセル，壁の時定数の最小 [s] とそのセル
    stiff_fric: (f64, usize),
    stiff_wall: (f64, usize),
    /// これまでの最大の（摩擦の減衰の速さ × 刻み）と，最小の（壁の時定数 / 刻み）
    stiff_seen: (f64, f64),
    /// 管端の状態（左，右．流速は管の正の向き）．端のセルの勾配に使う
    bnd: [Prim; 2],
    vessel: [Vessel; 2],
}

#[inline]
fn limit(l: Limiter, a: f64, b: f64) -> f64 {
    match l {
        Limiter::Minmod => minmod(a, b),
        Limiter::VanAlbada => {
            if a * b <= 0.0 { 0.0 } else { a * b * (a + b) / (a * a + b * b) }
        }
        Limiter::Mc => {
            if a * b <= 0.0 { 0.0 } else { minmod(0.5 * (a + b), 2.0 * minmod(a, b)) }
        }
    }
}

#[inline]
fn minmod(a: f64, b: f64) -> f64 {
    if a * b <= 0.0 {
        0.0
    } else if a.abs() < b.abs() {
        a
    } else {
        b
    }
}

fn arr(n: usize) -> [Vec<f64>; NV] {
    std::array::from_fn(|_| vec![0.0; n])
}

/// 容器の凍結した値．6 成分の気体では，$p_0 = \rho_0 R(T_0, \rho_0) T_0$ を $\rho_0$ について解く．
fn vessel_of(cfg: &PipeConfig, e: &EndConfig) -> Result<Vessel, Error> {
    match &cfg.real {
        None => Ok(Vessel { gas: cfg.gas, h: cfg.gas.cp() * e.t0 }),
        Some(rg) => {
            let mut w = Warm::default();
            let mut rho = e.p0 / (rg.r_air() * e.t0);
            let mut pr = rg.props(e.t0, rho, &e.y0, &mut w).map_err(|_| Error::Config("容器の熱物性が求まらない"))?;
            for _ in 0..30 {
                rho = e.p0 / (pr.r * e.t0);
                pr = rg.props(e.t0, rho, &e.y0, &mut w).map_err(|_| Error::Config("容器の熱物性が求まらない"))?;
            }
            Ok(Vessel { gas: Gas { gamma: (pr.cv + pr.r) / pr.cv, r: pr.r, mu: rg.viscosity(e.t0), pr: rg.pr }, h: pr.e + pr.r * e.t0 })
        }
    }
}

impl Pipe {
    /// 設定と初めの状態（セルごとの原始変数）から作る．
    pub fn new(cfg: PipeConfig, init: &[Prim]) -> Result<Self, Error> {
        stub!();
        let n = cfg.dx.len();
        if n < 3 || cfg.area.len() != n + 1 || cfg.diam.len() != n || init.len() != n {
            return Err(Error::Config("セルの数（3 以上）と，面，直径，初めの状態の数が合わない"));
        }
        if !(cfg.cfl > 0.0 && cfg.cfl <= 1.0) {
            return Err(Error::Config("CFL 数は 0 より大きく 1 以下"));
        }
        // 管の中の断面積の変化はなめらかなものだけ（隣の面の比 1.2 以下．急な変化は合流部か容積でつなぐ．S-07 の手順 2）
        for j in 0..n {
            let (a, b) = (cfg.area[j], cfg.area[j + 1]);
            if !(a > 0.0 && b > 0.0) {
                return Err(Error::Config("面の断面積は正"));
            }
            if a.max(b) > MAX_AREA_RATIO * a.min(b) {
                return Err(Error::Config("隣の面の断面積の比が 1.2 を超える（急な変化は，管を分けて合流部か容積でつなぐ）"));
            }
        }
        // E-P01：セルの体積
        let vol: Vec<f64> = (0..n).map(|i| 0.5 * cfg.dx[i] * (cfg.area[i] + cfg.area[i + 1])).collect();
        let mut q = arr(n);
        let mut temp = vec![300.0; n];
        let mut warm = vec![Warm::default(); n];
        for (i, w) in init.iter().enumerate() {
            if !(w.rho > 0.0 && w.p > 0.0 && w.rho.is_finite() && w.p.is_finite() && w.u.is_finite()) {
                return Err(Error::Config("初めの状態の密度と圧力は正で有限"));
            }
            let e = match &cfg.real {
                None => cfg.gas.energy(w.rho, w.p),
                Some(rg) => {
                    let (t, pr) = rg.temperature_p(w.rho, w.p, &w.y, 0.0, &mut warm[i]).map_err(|_| Error::Config("初めの状態の温度が区間の外"))?;
                    temp[i] = t;
                    pr.e
                }
            };
            q[0][i] = w.rho;
            q[1][i] = w.rho * w.u;
            q[2][i] = w.rho * (e + 0.5 * w.u * w.u);
            for k in 0..NY {
                q[3 + k][i] = w.rho * w.y[k];
            }
        }
        // 壁の熱容量（S-07 の手順 3）：内側の面積は E-P03 の熱の項と同じ 4V/D
        let (mut tw, mut cw, mut ae, mut gs) = (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n + 1]);
        if cfg.wall_mass.is_some() && cfg.monolith {
            return Err(Error::Config("触媒の担体の管には壁の熱容量を付けられない（担体の暖機 E-U02 は R-09 の範囲の外）"));
        }
        if let Some(wm) = cfg.wall_mass {
            let Some(ht) = cfg.heat else {
                return Err(Error::Config("壁の熱容量には，壁の熱の設定（初めの壁温と倍率）が要る"));
            };
            for i in 0..n {
                let (d, ai) = (cfg.diam[i], 4.0 * vol[i] / cfg.diam[i]);
                tw[i] = ht.tw;
                cw[i] = wm.rho * wm.c * ai * wm.thickness * (1.0 + wm.thickness / d);
                ae[i] = ai * (d + 2.0 * wm.thickness) / d;
                // 時定数が刻みの 10 倍より短い壁は受け付けない（層流の熱伝達率と，初めの状態の CFL の刻みで見る）
                let (mu, pr, cp) = match &cfg.real {
                    None => (cfg.gas.mu, cfg.gas.pr, cfg.gas.cp()),
                    Some(rg) => (rg.viscosity(init[i].p / (init[i].rho * rg.r_air())), rg.pr, 3.5 * rg.r_air()),
                };
                let h = ht.kh * 3.66 * cp * mu / (pr * d);
                let w = &init[i];
                let a = (1.4 * w.p / w.rho).sqrt();
                let dt = cfg.cfl * cfg.dx[i] / (w.u.abs() + a);
                if cw[i] / (h * ai + wm.h_e * ae[i]) < 10.0 * dt {
                    return Err(Error::Config("壁の時定数が刻みの 10 倍より短い"));
                }
            }
        }
        // 担体の熱容量（S-27 の手順 1，2，4）
        if let Some(mm) = cfg.mono_mass {
            if !cfg.monolith || cfg.wall_mass.is_some() || !mm.valid() {
                return Err(Error::Config("担体の熱容量：担体の管にだけ，壁の熱容量と同時でなく，前面の断面積と材料の密度と比熱は正で有限，開口率は 0 と 1 の間，熱伝導率と外側の熱伝達率は 0 以上，周りの温度は正"));
            }
            let Some(ht) = cfg.heat else {
                return Err(Error::Config("担体の熱容量には，壁の熱の設定（初めの担体の温度と倍率）が要る"));
            };
            if !(ht.tw > 0.0 && ht.tw.is_finite()) {
                return Err(Error::Config("担体の初めの温度は正で有限"));
            }
            let solid = (1.0 - mm.ofa) * mm.a_front; // 材料の断面積（開口率はここで 1 回だけ掛ける）
            let d_front = (4.0 * mm.a_front / std::f64::consts::PI).sqrt();
            for i in 0..n {
                tw[i] = ht.tw;
                cw[i] = mm.rho_s * mm.c_s * solid * cfg.dx[i]; // C_mono
                ae[i] = std::f64::consts::PI * d_front * cfg.dx[i];
            }
            for j in 1..n {
                gs[j] = mm.k_s * solid / (0.5 * (cfg.dx[j - 1] + cfg.dx[j])); // G_s
            }
            for i in 0..n {
                // 時定数が刻みの 10 倍より短い担体は受け付けない（層流の熱伝達率と，初めの状態の CFL の刻みで見る．軸方向は C/(2G_s)）
                let (d, ai) = (cfg.diam[i], 4.0 * vol[i] / cfg.diam[i]);
                let (mu, pr, cp) = match &cfg.real {
                    None => (cfg.gas.mu, cfg.gas.pr, cfg.gas.cp()),
                    Some(rg) => (rg.viscosity(init[i].p / (init[i].rho * rg.r_air())), rg.pr, 3.5 * rg.r_air()),
                };
                let h = ht.kh * 3.66 * cp * mu / (pr * d);
                let w = &init[i];
                let dt = cfg.cfl * cfg.dx[i] / (w.u.abs() + (1.4 * w.p / w.rho).sqrt());
                let g2 = gs[i] + gs[i + 1];
                if cw[i] / (h * ai + mm.h_e * ae[i]) < 10.0 * dt || (g2 > 0.0 && cw[i] / g2 < 10.0 * dt) {
                    return Err(Error::Config("担体の時定数が刻みの 10 倍より短い"));
                }
            }
        }
        let pb = [init[0].p, init[n - 1].p];
        let vessel = [vessel_of(&cfg, &cfg.left)?, vessel_of(&cfg, &cfg.right)?];
        Ok(Pipe {
            n,
            vol,
            init: q.clone(),
            q0: arr(n),
            k: arr(n),
            w: arr(n),
            sl: arr(n),
            f: vec![Flux::default(); n + 1],
            gstar: vec![1.4; n],
            e0star: vec![0.0; n],
            df_on: false,
            fe_l: vec![0.0; n + 1],
            fe_r: vec![0.0; n + 1],
            df_energy: 0.0,
            temp,
            gam: vec![1.4; n],
            rg: vec![287.0; n],
            dlow: vec![[0.0; 3]; n],
            face_approx: FACE_APPROX.load(std::sync::atomic::Ordering::Relaxed),
            ecell: vec![0.0; n],
            warm,
            warm_eq: vec![Warm::default(); n],
            end_override: [None, None],
            produced: [0.0; 2],
            q,
            t: 0.0,
            steps: 0,
            last_dt: 0.0,
            pb,
            ps_cache: Default::default(),
            stopped: None,
            stats: EndStats::default(),
            tstats: ThermoStats::default(),
            inflow: [0.0; NV],
            inflow0: [0.0; NV],
            end_in: [[0.0; NV]; 2],
            end_in0: [[0.0; NV]; 2],
            qw_sum: 0.0,
            qw_sum0: 0.0,
            qwall: 0.0,
            tw,
            tw0: vec![0.0; n],
            ktw: vec![0.0; n],
            cw,
            ae,
            gs,
            qout: 0.0,
            qout0: 0.0,
            stiff_fric: (0.0, 0),
            stiff_wall: (f64::INFINITY, 0),
            stiff_seen: (0.0, f64::INFINITY),
            bnd: [init[0], init[n - 1]],
            vessel,
            cfg,
        })
    }

    pub fn n(&self) -> usize {
        self.n
    }
    pub fn time(&self) -> f64 {
        self.t
    }
    pub fn steps(&self) -> u64 {
        self.steps
    }
    pub fn last_dt(&self) -> f64 {
        self.last_dt
    }
    pub fn config(&self) -> &PipeConfig {
        &self.cfg
    }

    pub fn end_stats(&self) -> EndStats {
        self.stats
    }
    pub fn thermo_stats(&self) -> ThermoStats {
        self.tstats
    }
    /// double-flux で，6 成分の式に戻したときのエネルギーの変化の積算 [J]（保存の崩れ）．
    /// 反応で生じた CO と NO の質量の積算 [kg]．
    pub fn produced(&self) -> [f64; 2] {
        self.produced
    }
    pub fn double_flux_energy(&self) -> f64 {
        self.df_energy
    }
    /// 管端から入った質量，全エネルギー（壁の熱を含む），成分の積算（運動量の欄は使わない）．保存の検査に使う．
    pub fn inflow(&self) -> [f64; NV] {
        self.inflow
    }
    /// 壁から気体へ入った熱の積算 [J]（作ってから．段の重みで）．
    pub fn wall_heat_total(&self) -> f64 {
        self.qw_sum
    }
    /// 端（`left`）から管へ入った質量，全エネルギー，成分の積算（運動量の欄は使わない．S-13 の手順 5）．
    pub fn end_inflow(&self, left: bool) -> [f64; NV] {
        self.end_in[if left { 0 } else { 1 }]
    }
    pub fn volume(&self, i: usize) -> f64 {
        self.vol[i]
    }
    /// 管端の状態（`left` が真なら左．流速は管の正の向き）．
    pub fn boundary(&self, left: bool) -> Prim {
        self.bnd[if left { 0 } else { 1 }]
    }
    /// セルの中心の位置（左の端から）．
    pub fn x(&self, i: usize) -> f64 {
        self.cfg.dx[..i].iter().sum::<f64>() + 0.5 * self.cfg.dx[i]
    }
    /// これまでの源の項の硬さ：最大の（摩擦の減衰の速さ × 刻み）と，最小の（壁の時定数 / 刻み）．
    pub fn stiffness(&self) -> (f64, f64) {
        self.stiff_seen
    }
    /// 壁温（セルごと）．壁の熱容量が無ければ固定の値（E-U00）．
    pub fn wall_temperature(&self, i: usize) -> f64 {
        match (self.has_mass(), &self.cfg.heat) {
            (true, _) => self.tw[i],
            (false, Some(h)) => h.tw,
            _ => f64::NAN,
        }
    }
    /// 壁温（担体の温度）の分布を与え直す（壁か担体の熱容量を持つ管だけ．初めの分布を一様でなくするとき．S-27 のテストの 3，4）．
    pub fn set_wall_temperature(&mut self, f: impl Fn(usize) -> f64) {
        if self.has_mass() {
            for i in 0..self.n {
                self.tw[i] = f(i);
            }
        }
    }
    /// 壁か担体の熱容量を持つか（壁温が状態か．E-U01，E-U02）．
    fn has_mass(&self) -> bool {
        self.cfg.wall_mass.is_some() || self.cfg.mono_mass.is_some()
    }
    /// 外側の熱伝達率と周りの温度（壁か担体の熱容量の設定から）．
    fn outer(&self) -> Option<(f64, f64)> {
        match (self.cfg.wall_mass, self.cfg.mono_mass) {
            (Some(w), _) => Some((w.h_e, w.t_amb)),
            (None, Some(m)) => Some((m.h_e, m.t_amb)),
            _ => None,
        }
    }
    /// 壁の熱容量の和 $\sum_i C_{w,i} T_{w,i}$ [J]（保存の検査）と，外へ出た熱の積算 [J]．担体の熱容量（S-27）も同じ．
    pub fn wall_energy(&self) -> (f64, f64) {
        ((0..self.n).map(|i| self.cw[i] * self.tw[i]).sum(), self.qout)
    }
    /// セルの温度（最後に原始変数を求めた時点）．
    pub fn temperature(&self, i: usize) -> f64 {
        self.temp[i]
    }

    /// セルの温度と原始変数を，保存量から求め直す（管の状態は変えない．6 成分の気体のみ．A/F センサの初めの値に使う）．
    pub fn fresh_cell(&self, i: usize) -> Result<(f64, Prim), crate::thermo::ThermoFail> {
        let rgas = self.cfg.real.as_ref().ok_or(crate::thermo::ThermoFail::OutOfRange)?;
        let rho = self.q[0][i];
        let u = self.q[1][i] / rho;
        let e = self.q[2][i] / rho - 0.5 * u * u;
        let mut y = [0.0; NY];
        for k in 0..NY {
            y[k] = self.q[3 + k][i] / rho;
        }
        let mut warm = self.warm[i];
        let (t, pr) = rgas.temperature(rho, e, &y, self.temp[i], &mut warm)?; // E-H01
        Ok((t, Prim { rho, u, p: rho * pr.r * t, y }))
    }

    /// セルの原始変数（E-P05〜E-P09）．6 成分の気体では，最後に原始変数を求めた時点の圧力．
    pub fn prim(&self, i: usize) -> Prim {
        let rho = self.q[0][i];
        let u = self.q[1][i] / rho;
        let mut y = [0.0; NY];
        for k in 0..NY {
            y[k] = self.q[3 + k][i] / rho;
        }
        let p = match &self.cfg.real {
            None => self.cfg.gas.pressure(rho, self.q[2][i] / rho - 0.5 * u * u),
            Some(_) => rho * self.rg[i] * self.temp[i],
        };
        Prim { rho, u, p, y }
    }

    /// 管の中の質量，全エネルギー，成分の質量の和（保存の検査）．
    pub fn totals(&self) -> [f64; NV] {
        std::array::from_fn(|v| (0..self.n).map(|i| self.q[v][i] * self.vol[i]).sum())
    }

    /// 管端の容器を変える（E-E01 の開口の比，容器の圧力と温度）．
    pub fn set_input(&mut self, left: EndConfig, right: EndConfig) -> Result<(), Error> {
        let v = [vessel_of(&self.cfg, &left)?, vessel_of(&self.cfg, &right)?];
        self.cfg.left = left;
        self.cfg.right = right;
        self.vessel = v;
        Ok(())
    }

    /// 初めの状態に戻す．
    pub fn reset(&mut self) {
        for v in 0..NV {
            self.q[v].copy_from_slice(&self.init[v]);
        }
        self.t = 0.0;
        self.steps = 0;
        self.stopped = None;
        self.stats = EndStats::default();
        self.inflow = [0.0; NV];
        self.end_in = [[0.0; NV]; 2];
        self.qw_sum = 0.0;
        self.produced = [0.0; 2];
    }

    /// 原始変数の写しを `out` に書く（`out` の長さは $N$）．
    pub fn snapshot(&mut self, out: &mut [Prim]) -> Result<(), Error> {
        self.primitives().map_err(|cell| Error::NonPhysical { cell, time: self.t })?;
        for (i, o) in out.iter_mut().enumerate().take(self.n) {
            *o = self.prim(i);
        }
        Ok(())
    }

    /// セルの原始変数と熱物性（E-P05〜E-P09，E-H01〜E-H06）．求まらないセルの番号を返す．
    fn primitives(&mut self) -> Result<(), usize> {
        let g = self.cfg.gas;
        for i in 0..self.n {
            let rho = self.q[0][i];
            if !(rho > 0.0 && rho.is_finite()) {
                return Err(i);
            }
            let u = self.q[1][i] / rho; // E-P06
            let e = self.q[2][i] / rho - 0.5 * u * u; // E-P07，E-P09
            self.w[0][i] = rho; // E-P05
            self.w[1][i] = u;
            let mut y = [0.0; NY];
            for k in 0..NY {
                y[k] = self.q[3 + k][i] / rho; // E-P08
                self.w[3 + k][i] = y[k];
            }
            let p = match &self.cfg.real {
                Some(_) if self.df_on => {
                    self.gam[i] = self.gstar[i];
                    (self.gstar[i] - 1.0) * rho * (e - self.e0star[i])
                }
                None => {
                    self.temp[i] = g.temperature(e);
                    self.gam[i] = g.gamma;
                    self.rg[i] = g.r;
                    g.pressure(rho, e) // E-H03
                }
                Some(rgas) => {
                    self.tstats.cells += 1;
                    let (t, pr) = rgas.temperature(rho, e, &y, self.temp[i], &mut self.warm[i]).map_err(|_| i)?; // E-H01
                    self.temp[i] = t;
                    self.gam[i] = (pr.cv + pr.r) / pr.cv; // E-H04，E-H05
                    self.rg[i] = pr.r; // E-H02
                    self.dlow[i] = if self.face_approx && t > rgas.t_lo {
                        let (alg, r_alg) = rgas.low_comp(&y);
                        let lp = rgas.props_alg(t, &y, &alg);
                        [pr.r - r_alg, pr.e - lp.e, pr.cv - lp.cv]
                    } else {
                        [0.0; 3]
                    };
                    rho * pr.r * t // E-H03
                }
            };
            if !(p > 0.0 && p.is_finite() && (0..NY).all(|k| y[k].is_finite())) {
                return Err(i);
            }
            self.ecell[i] = e;
            self.w[2][i] = p;
        }
        Ok(())
    }

    /// E-P12：時間の刻み．
    fn dt(&self) -> f64 {
        let mut m = f64::INFINITY;
        for i in 0..self.n {
            let a = (self.gam[i] * self.w[2][i] / self.w[0][i]).sqrt(); // E-H06
            m = m.min(self.cfg.dx[i] / (self.w[1][i].abs() + a));
        }
        self.cfg.cfl * m
    }

    #[inline]
    fn cell(&self, i: usize) -> Prim {
        let mut y = [0.0; NY];
        for k in 0..NY {
            y[k] = self.w[3 + k][i];
        }
        Prim { rho: self.w[0][i], u: self.w[1][i], p: self.w[2][i], y }
    }

    #[inline]
    fn cell_side(&self, i: usize) -> Side {
        Side { w: self.cell(i), e: self.ecell[i], a: (self.gam[i] * self.w[2][i] / self.w[0][i]).sqrt() }
    }

    /// E-P10：勾配（不等間隔の格子．基底の 4 成分は共通の制限の係数）．端のセルは，管端の状態を隣として使う．
    fn slopes(&mut self) {
        let n = self.n;
        let lim = self.cfg.limiter;
        for i in 1..n - 1 {
            let hm = 0.5 * (self.cfg.dx[i - 1] + self.cfg.dx[i]);
            let hp = 0.5 * (self.cfg.dx[i] + self.cfg.dx[i + 1]);
            self.slope_cell(i, lim, hm, hp, |w, v| (w[v][i - 1], w[v][i + 1]));
        }
        let b = self.bnd;
        let bv = |p: &Prim, v: usize| match v {
            0 => p.rho,
            1 => p.u,
            2 => p.p,
            _ => p.y[v - 3],
        };
        let (d0, dn) = (self.cfg.dx[0], self.cfg.dx[n - 1]);
        self.slope_cell(0, lim, 0.5 * d0, 0.5 * (d0 + self.cfg.dx[1]), |w, v| (bv(&b[0], v), w[v][1]));
        self.slope_cell(n - 1, lim, 0.5 * (self.cfg.dx[n - 2] + dn), 0.5 * dn, |w, v| (w[v][n - 2], bv(&b[1], v)));
    }

    #[inline(always)]
    fn slope_cell(&mut self, i: usize, lim: Limiter, hm: f64, hp: f64, nb: impl Fn(&[Vec<f64>; NV], usize) -> (f64, f64)) {
        // 密度，流速，圧力と，内訳の CO，NO は個別に制限する
        for v in (0..3).chain(3 + NB..NV) {
            let (wl, wr) = nb(&self.w, v);
            let c = self.w[v][i];
            self.sl[v][i] = limit(lim, (c - wl) / hm, (wr - c) / hp);
        }
        // 基底の 4 成分は共通の係数（面の左右でも和が 1）
        let mut theta = 1.0_f64;
        let mut cs = [0.0; NB];
        for (k, ck) in cs.iter_mut().enumerate() {
            let v = 3 + k;
            let (wl, wr) = nb(&self.w, v);
            let c0 = self.w[v][i];
            let (sm, sp) = ((c0 - wl) / hm, (wr - c0) / hp);
            let c = 0.5 * (sm + sp);
            if c != 0.0 {
                theta = theta.min((limit(lim, sm, sp) / c).clamp(0.0, 1.0));
            }
            *ck = c;
        }
        for (k, c) in cs.iter().enumerate() {
            self.sl[3 + k][i] = theta * c;
        }
    }

    /// 面の状態（再構成した原始変数と，その熱物性）．求まらなければセルの値（1 次）．
    #[inline]
    fn face(&mut self, i: usize, side: f64) -> Side {
        let h = 0.5 * side * self.cfg.dx[i];
        let mut y = [0.0; NY];
        for k in 0..NY {
            y[k] = self.w[3 + k][i] + h * self.sl[3 + k][i];
        }
        let w = Prim { rho: self.w[0][i] + h * self.sl[0][i], u: self.w[1][i] + h * self.sl[1][i], p: self.w[2][i] + h * self.sl[2][i], y };
        if !(w.rho > 0.0 && w.p > 0.0) {
            return self.cell_side(i);
        }
        if self.df_on {
            let g = self.gstar[i];
            return Side { w, e: w.p / ((g - 1.0) * w.rho) + self.e0star[i], a: (g * w.p / w.rho).sqrt() };
        }
        match &self.cfg.real {
            None => {
                let g = &self.cfg.gas;
                Side { w, e: g.energy(w.rho, w.p), a: g.sound(w.rho, w.p) }
            }
            Some(rgas) if self.face_approx && self.temp[i] > rgas.t_lo => {
                // 試作：熱いセルの面は，平衡を解かない．代数の解の組成での量に，セルでの差を足す
                self.tstats.faces += 1;
                let [dr, de, dcv] = self.dlow[i];
                let (alg, r_alg) = rgas.low_comp(&w.y);
                let r_f = r_alg + dr;
                let t = w.p / (w.rho * r_f);
                if !(crate::thermo::T_MIN..=crate::thermo::T_MAX).contains(&t) {
                    return self.cell_side(i);
                }
                let lp = rgas.props_alg(t, &w.y, &alg);
                let cv = lp.cv + dcv;
                Side { w, e: lp.e + de, a: ((cv + r_f) / cv * w.p / w.rho).sqrt() }
            }
            Some(rgas) => {
                self.tstats.faces += 1;
                let mut warm = self.warm[i];
                // 初めの値は，セルの気体定数での $p/(\rho R)$（$R$ は温度にゆっくり変わるので，割線法が 2 回ほどで止まる）
                match rgas.temperature_p(w.rho, w.p, &w.y, w.p / (w.rho * self.rg[i]), &mut warm) {
                    Ok((t, pr)) => {
                        if t <= rgas.t_lo {
                            self.tstats.faces_direct += 1;
                        }
                        let gam = (pr.cv + pr.r) / pr.cv;
                        Side { w, e: pr.e, a: (gam * w.p / w.rho).sqrt() }
                    }
                    Err(_) => self.cell_side(i),
                }
            }
        }
    }

    fn end_flux(&mut self, left: bool) -> Result<Flux, Error> {
        let slot = if left { 0 } else { 1 };
        let r = match self.end_override[slot].take() {
            // 合流部が求めた流束をそのまま使う（S-06：流束を 1 回だけ求めて共有する）
            Some(r) => r,
            None => {
                let (ec, ves) = (if left { self.cfg.left } else { self.cfg.right }, self.vessel[slot]);
                let r = self.end_trial(left, &ec, ves.gas.gamma, ves.gas.r, ves.h)?;
                self.stats.solves += 1;
                self.stats.iters += r.iters as u64;
                let b = match r.iters { 0 => 0, 1..=2 => 1, 3..=5 => 2, 6..=10 => 3, 11..=20 => 4, _ => 5 };
                self.stats.hist[b] += 1;
                if r.iters > self.stats.max_iters {
                    self.stats.max_iters = r.iters;
                    self.stats.worst = (ec.psi, r.p_star / ec.p0, r.at_edge);
                }
                r
            }
        };
        self.pb[slot] = r.p_b;
        self.bnd[slot] = r.bnd;
        Ok(r.flux)
    }

    /// 管端の方程式（S-02）を，与えた容器の値で解く（管の状態は変えない）．流束と管端の状態は管の正の向き．
    /// `gamma`，`r` は容器の凍結した比熱比と気体定数，`h` は容器の比全 enthalpy．
    pub fn end_trial(&self, left: bool, ec: &EndConfig, gamma: f64, r: f64, h: f64) -> Result<EndResult, Error> {
        self.end_trial_gen(left, ec, gamma, r, h, &end::throat)
    }

    /// `end_trial` と同じ．絞りを通る質量の流束を `th` に替える（S-26：1 次元のスクロールの端のタービン．`end::solve_gen`）．
    /// 返す値に，端のセルの凍結した比熱比と気体定数（`th` に渡したもの）を添える．
    pub fn end_trial_gen<T: Fn(&Gas, &Gas, &EndConfig, f64, f64, f64, bool) -> f64>(&self, left: bool, ec: &EndConfig, gamma: f64, r: f64, h: f64, th: &T) -> Result<EndResult, Error> {
        let (i, slot) = if left { (0, 0) } else { (self.n - 1, 1) };
        // 管端の方程式に渡すのは，端のセルの値を面まで外挿した値（勾配は内側の 2 つの差を制限したもの）．正でなければセルの値
        let mut c = self.cell(i);
        let (i1, i2, hh) = if left { (1, 2, -0.5 * self.cfg.dx[0]) } else { (self.n - 2, self.n - 3, 0.5 * self.cfg.dx[self.n - 1]) };
        let d1 = 0.5 * (self.cfg.dx[i] + self.cfg.dx[i1]);
        let d2 = 0.5 * (self.cfg.dx[i1] + self.cfg.dx[i2]);
        let ext = |v: usize| -> f64 {
            let (w0, w1, w2) = (self.w[v][i], self.w[v][i1], self.w[v][i2]);
            let (s1, s2) = if left { ((w1 - w0) / d1, (w2 - w1) / d2) } else { ((w0 - w1) / d1, (w1 - w2) / d2) };
            w0 + hh * limit(self.cfg.limiter, s1, s2)
        };
        let f = Prim { rho: ext(0), u: ext(1), p: ext(2), y: c.y };
        // S-02 の手順 3：外挿した面の温度（p/ρ）が，温度そのものを半セル先へ線形に外挿した範囲 [T0, 1.5 T0 − 0.5 T1] に端の値の 5 % を足した幅を出るか，
        // 6 成分の気体で温度の逆算の範囲を出るなら，端のセルの値を使う（熱い既燃ガスと冷たい空気の境目で，密度と圧力を別々に外挿して温度が跳ねるのを防ぐ）
        let pr = |w: &Prim| w.p / w.rho;
        let (t0, t1) = (pr(&self.cell(i)), pr(&self.cell(i1)));
        let te = 1.5 * t0 - 0.5 * t1;
        let (lo, hi) = (t0.min(te) - 0.05 * t0, t0.max(te) + 0.05 * t0);
        let in_range = |w: &Prim| self.cfg.real.is_none() || (crate::thermo::T_MIN..=crate::thermo::T_MAX).contains(&(w.p / (w.rho * self.rg[i])));
        if f.rho > 0.0 && f.p > 0.0 && pr(&f) >= lo && pr(&f) <= hi && in_range(&f) {
            c = f;
        }
        if left {
            c.u = -c.u;
        }
        // Q-05：端のセルの凍結した比熱比と気体定数
        let cg = Gas { gamma: self.gam[i], r: self.rg[i], mu: self.cfg.gas.mu, pr: self.cfg.gas.pr };
        let gv = Gas { gamma, r, mu: self.cfg.gas.mu, pr: self.cfg.gas.pr };
        let real = self.cfg.real.as_ref();
        let (y_i, r_i, warm0) = (c.y, self.rg[i], self.warm[i]);
        let h_out = |rho: f64, p: f64| -> f64 {
            match real {
                None => cg.gamma / (cg.gamma - 1.0) * p / rho,
                Some(rgas) => {
                    let mut w = warm0;
                    match rgas.temperature_p(rho, p, &y_i, p / (rho * r_i), &mut w) {
                        Ok((_, pr)) => pr.e + p / rho,
                        Err(_) => f64::NAN,
                    }
                }
            }
        };
        let key = [c.rho.to_bits(), c.u.to_bits(), c.p.to_bits(), cg.gamma.to_bits(), cg.r.to_bits()];
        let ps = match self.ps_cache[slot].get() {
            Some((k, v)) if k == key => v,
            _ => {
                let v = end::rest_pressure(&cg, &c).map_err(|fail| Error::End { left, fail, time: self.t })?;
                self.ps_cache[slot].set(Some((key, v)));
                v
            }
        };
        let r = end::solve_gen(&cg, &gv, &c, ec, self.pb[slot], h_out, h, Some(ps), th).map_err(|fail| Error::End { left, fail, time: self.t })?;
        if !r.flux.e.is_finite() {
            return Err(Error::End { left, fail: EndFail::Vacuum, time: self.t });
        }
        let yb = if r.u_b > 0.0 { c.y } else { ec.y0 };
        let bnd = Prim { rho: r.rho_b, u: if left { -r.u_b } else { r.u_b }, p: r.p_b, y: yb };
        let mut f = r.flux;
        if left {
            // 端へ向かう向き（左）から，管の正の向きへ直す
            f.m = -f.m;
            f.e = -f.e;
            for y in f.y.iter_mut() {
                *y = -*y;
            }
        }
        Ok(EndResult { flux: f, bnd, p_b: r.p_b, iters: r.iters, p_star: r.p_star, at_edge: r.at_edge })
    }

    /// 端のセルの凍結した比熱比と気体定数（Q-05．管端の方程式に渡す値）と，端のセルの温度と密度（右の端なら `left` は偽）．
    pub fn end_gas(&self, left: bool) -> (Gas, f64, f64) {
        let i = if left { 0 } else { self.n - 1 };
        let c = self.cell(i);
        (Gas { gamma: self.gam[i], r: self.rg[i], mu: self.cfg.gas.mu, pr: self.cfg.gas.pr }, self.temp[i], c.rho)
    }

    /// 次の段の右辺で，管端の方程式を解かずに使う流束と管端の状態（合流部．S-06）．
    pub fn set_end_override(&mut self, left: bool, r: EndResult) {
        self.end_override[if left { 0 } else { 1 }] = Some(r);
    }

    /// 右辺 $dq/dt$ を `k` に書く（E-P01〜E-P04 と源の項）．原始変数は求めてあること．
    fn rhs(&mut self) -> Result<(), Error> {
        let n = self.n;
        crate::probe::at(crate::probe::PIPE_END);
        self.f[0] = self.end_flux(true)?;
        self.f[n] = self.end_flux(false)?;
        crate::probe::at(crate::probe::PIPE_RHS);
        self.slopes();
        let mut left = self.face(0, 1.0);
        self.fe_l[0] = self.f[0].e;
        self.fe_r[0] = self.f[0].e;
        self.fe_l[n] = self.f[n].e;
        self.fe_r[n] = self.f[n].e;
        for j in 1..n {
            let r = self.face(j, -1.0);
            if self.df_on {
                // 質量，運動量，成分の流束はエネルギーに依らないので 1 つ．エネルギーは，左右のセルそれぞれの凍結した式で求めた 2 つ
                let fe = |g: f64, e0: f64, s: &Side| Side { e: s.w.p / ((g - 1.0) * s.w.rho) + e0, ..*s };
                let (gl, el, gr, er) = (self.gstar[j - 1], self.e0star[j - 1], self.gstar[j], self.e0star[j]);
                let fl = hllc(&fe(gl, el, &left), &fe(gl, el, &r));
                let fr = hllc(&fe(gr, er, &left), &fe(gr, er, &r));
                self.fe_l[j] = fl.e;
                self.fe_r[j] = fr.e;
                self.f[j] = fl;
            } else {
                self.f[j] = hllc(&left, &r); // E-P11
                self.fe_l[j] = self.f[j].e;
                self.fe_r[j] = self.f[j].e;
            }
            if j < n - 1 {
                left = self.face(j, 1.0);
            }
        }
        crate::probe::at(crate::probe::PIPE_SOURCE);
        self.qwall = 0.0;
        let base = self.cfg.gas;
        for i in 0..n {
            let (al, ar) = (self.cfg.area[i], self.cfg.area[i + 1]);
            let (fl, fr) = (self.f[i], self.f[i + 1]);
            let v = self.vol[i];
            let d = self.cfg.diam[i];
            let (rho, u, p) = (self.w[0][i], self.w[1][i], self.w[2][i]);
            // 壁の式に使う，このセルの凍結した値
            // 粘性係数：検証用の気体は一定（E-F07），6 成分の気体はセルの温度の Sutherland の式（E-F06）
            let (mu, pr) = match &self.cfg.real {
                None => (base.mu, base.pr), // E-F07
                Some(rg) => (rg.viscosity(self.temp[i]), rg.pr),
            };
            let g = Gas { gamma: self.gam[i], r: self.rg[i], mu, pr };
            // E-P01：質量
            self.k[0][i] = -(ar * fr.m - al * fl.m) / v;
            // E-P02：運動量（断面積の項は静止を保つ形）．E-F03：摩擦
            let tau = match &self.cfg.friction {
                Some(fr) => wall::shear(&g, fr, rho, u, d),
                None => 0.0,
            };
            self.k[1][i] = (-(ar * fr.mom - al * fl.mom) + p * (ar - al)) / v - 4.0 / d * tau;
            // 摩擦の減衰の速さ（u についての線形化．乱流は u|u| の微分で 2 倍）．u = 0 では層流の式の極限
            if let Some(fr) = &self.cfg.friction {
                let lam = if u.abs() > 0.0 { 8.0 * tau.abs() / (rho * d * u.abs()) } else { 2.0 * fr.kf * fr.f_re * mu / (rho * d * d) };
                if lam > self.stiff_fric.0 {
                    self.stiff_fric = (lam, i);
                }
            }
            // E-P03：全エネルギー．E-F04，E-F05：壁の熱
            let qw = match &self.cfg.heat {
                Some(ht) => {
                    let h = wall::heat_coeff(&g, self.cfg.friction.as_ref(), ht, rho, u, d);
                    // 壁温：熱容量があればセルの状態（E-U01），なければ一定（E-U00）
                    let tw = if self.has_mass() { self.tw[i] } else { ht.tw };
                    wall::heat_flux(h, tw, self.temp[i])
                }
                None => 0.0,
            };
            // 壁から気体への熱 [W] を 1 回だけ求め，気体に足し，壁から引く（S-07 の手順 3 の 3）
            let q_gas = 4.0 / d * qw * v;
            self.k[2][i] = -(ar * self.fe_l[i + 1] - al * self.fe_r[i]) / v + q_gas / v;
            self.qwall += q_gas;
            if let Some((h_e, t_amb)) = self.outer() {
                self.ktw[i] = if self.cfg.mono_mass.is_some() {
                    // 軸方向の熱：隣どうしで符号が逆の同じ数（S-27 の手順 3）
                    let cond = if i + 1 < n { self.gs[i + 1] * (self.tw[i + 1] - self.tw[i]) } else { 0.0 } - if i > 0 { self.gs[i] * (self.tw[i] - self.tw[i - 1]) } else { 0.0 };
                    wall::mono_rate(self.cw[i], q_gas, cond, h_e, self.ae[i], t_amb, self.tw[i]) // E-U02
                } else {
                    wall::wall_rate(self.cw[i], q_gas, h_e, self.ae[i], t_amb, self.tw[i]) // E-U01
                };
                // 壁の時定数 C_w / (h_c A_i + h_e A_e)（h_c は q_w / (T_w − T) から．差が 0 なら熱伝達率を直接求めない分，飛ばす）
                let dtw = self.tw[i] - self.temp[i];
                if dtw != 0.0 {
                    let tau_w = self.cw[i] / ((qw / dtw).abs() * 4.0 * v / d + h_e * self.ae[i]);
                    if tau_w < self.stiff_wall.0 {
                        self.stiff_wall = (tau_w, i);
                    }
                }
            }
            // E-P04：成分（段階 1a，1b では反応なし．$\dot\omega_k = 0$）
            for k in 0..NY {
                self.k[3 + k][i] = -(ar * fr.y[k] - al * fl.y[k]) / v;
            }
        }
        Ok(())
    }

    fn fail(&mut self, e: Error) -> Error {
        self.df_on = false;
        self.end_override = [None, None];
        for v in 0..NV {
            self.q[v].copy_from_slice(&self.q0[v]);
        }
        self.tw.copy_from_slice(&self.tw0);
        self.qout = self.qout0;
        self.inflow = self.inflow0;
        self.end_in = self.end_in0;
        self.qw_sum = self.qw_sum0;
        let _ = self.primitives();
        self.stopped = Some(e);
        e
    }

    /// 1 ステップ進める（3 段 3 次の SSP Runge–Kutta）．`dt_max` より長くは進めない．進んだ時間を返す．
    pub fn step_once(&mut self, dt_max: f64) -> Result<f64, Error> {
        stub!();
        let dt = self.begin_step()?.min(dt_max);
        for s in 0..3 {
            self.stage(s, dt)?;
        }
        self.finish_step(dt)
    }

    /// ステップの初め：状態を写し，原始変数を求め，CFL の刻み（E-P12）を返す（系が段ごとに進めるための窓口．S-05）．
    pub fn begin_step(&mut self) -> Result<f64, Error> {
        if let Some(e) = self.stopped {
            return Err(e);
        }
        for v in 0..NV {
            self.q0[v].copy_from_slice(&self.q[v]);
        }
        self.tw0.copy_from_slice(&self.tw);
        self.qout0 = self.qout;
        self.inflow0 = self.inflow;
        self.end_in0 = self.end_in;
        self.qw_sum0 = self.qw_sum;
        if let Err(cell) = self.primitives() {
            return Err(self.fail(Error::NonPhysical { cell, time: self.t }));
        }
        let dt = self.dt();
        if self.cfg.double_flux && self.cfg.real.is_some() {
            for i in 0..self.n {
                let (rho, p) = (self.w[0][i], self.w[2][i]);
                self.gstar[i] = self.gam[i];
                self.e0star[i] = self.ecell[i] - p / ((self.gam[i] - 1.0) * rho);
            }
            self.df_on = true;
        }
        Ok(dt)
    }

    /// SSP-RK3 の段 `s`（0，1，2）：右辺（管端の流束を 1 回だけ求める）と更新と，段の後の原始変数．
    pub fn stage(&mut self, s: usize, dt: f64) -> Result<(), Error> {
        let (a, b, wgt) = SSP_RK3[s];
        crate::probe::at(crate::probe::PIPE_RHS);
        self.stiff_fric = (0.0, 0);
        self.stiff_wall = (f64::INFINITY, 0);
        if let Err(e) = self.rhs() {
            return Err(self.fail(e));
        }
        crate::probe::at(crate::probe::PIPE_UPDATE);
        // 源の項の硬さを見る（陽な SSP-RK3 の安定と精度の目安．超えたら値を丸めて続けずに止める）
        let (lf, lw) = (self.stiff_fric.0 * dt, self.stiff_wall.0 / dt);
        self.stiff_seen = (self.stiff_seen.0.max(lf), self.stiff_seen.1.min(lw));
        if lf > 1.0 {
            return Err(self.fail(Error::Stiff { cell: self.stiff_fric.1, time: self.t }));
        }
        if lw < 10.0 {
            return Err(self.fail(Error::Stiff { cell: self.stiff_wall.1, time: self.t }));
        }
        let (a0, an, n) = (self.cfg.area[0], self.cfg.area[self.n], self.n);
        let (f0, fnn) = (self.f[0], self.f[n]);
        self.inflow[0] += wgt * dt * (a0 * f0.m - an * fnn.m);
        self.inflow[2] += wgt * dt * (a0 * f0.e - an * fnn.e + self.qwall);
        self.qw_sum += wgt * dt * self.qwall;
        for k in 0..NY {
            self.inflow[3 + k] += wgt * dt * (a0 * f0.y[k] - an * fnn.y[k]);
        }
        for (side, (a, f, sg)) in [(a0, f0, 1.0), (an, fnn, -1.0)].into_iter().enumerate() {
            let e = &mut self.end_in[side];
            e[0] += wgt * dt * sg * a * f.m;
            e[2] += wgt * dt * sg * a * f.e;
            for k in 0..NY {
                e[3 + k] += wgt * dt * sg * a * f.y[k];
            }
        }
        for v in 0..NV {
            let (q, q0, k) = (&mut self.q[v], &self.q0[v], &self.k[v]);
            for i in 0..q.len() {
                q[i] = a * q0[i] + b * (q[i] + dt * k[i]);
            }
        }
        // 壁温を同じ段，同じ係数で更新する．外へ出た熱を積算する（保存の検査）
        if let Some((h_e, t_amb)) = self.outer() {
            for i in 0..self.n {
                self.qout += wgt * dt * h_e * self.ae[i] * (self.tw[i] - t_amb);
                self.tw[i] = a * self.tw0[i] + b * (self.tw[i] + dt * self.ktw[i]);
            }
        }
        crate::probe::at(crate::probe::PIPE_PRIM);
        // 段の後の状態の原始変数（次の段の右辺にも使う）．求まらなければ止める
        if let Err(cell) = self.primitives() {
            self.df_on = false;
            return Err(self.fail(Error::NonPhysical { cell, time: self.t }));
        }
        Ok(())
    }

    /// ステップの終わり：double-flux の戻し，反応の段，時刻．進んだ時間を返す．
    pub fn finish_step(&mut self, dt: f64) -> Result<f64, Error> {
        self.finish_react(dt)?;
        Ok(self.advance(dt))
    }

    /// ステップの終わりのうち，失敗しうる部分（double-flux の戻し，反応の段）．失敗したらステップの前に戻す．
    pub fn finish_react(&mut self, dt: f64) -> Result<(), Error> {
        if self.df_on {
            // double-flux：凍結した式で求めた圧力を保ち，6 成分の式の内部エネルギーに戻す（エネルギーは厳密には保存しない）
            self.df_on = false;
            if let Some(rgas) = self.cfg.real.clone() {
                for i in 0..self.n {
                    let (rho, u, p) = (self.w[0][i], self.w[1][i], self.w[2][i]);
                    let mut y = [0.0; NY];
                    for k in 0..NY {
                        y[k] = self.w[3 + k][i];
                    }
                    let Ok((t, pr)) = rgas.temperature_p(rho, p, &y, self.temp[i], &mut self.warm[i]) else {
                        return Err(self.fail(Error::NonPhysical { cell: i, time: self.t }));
                    };
                    self.temp[i] = t;
                    let new = rho * (pr.e + 0.5 * u * u);
                    self.df_energy += (new - self.q[2][i]) * self.vol[i];
                    self.q[2][i] = new;
                }
            }
        }
        if self.cfg.reactions {
            if let Err(cell) = self.react(dt) {
                return Err(self.fail(Error::Chemistry { cell, time: self.t }));
            }
        }
        Ok(())
    }

    /// ステップの終わりのうち，失敗しない部分（時刻を進める）．進んだ時間を返す．
    pub fn advance(&mut self, dt: f64) -> f64 {
        self.t += dt;
        self.steps += 1;
        self.last_dt = dt;
        dt
    }

    /// 途中で止めた系が，このステップの前の状態に戻すときに呼ぶ．
    pub fn abort(&mut self, e: Error) -> Error {
        self.fail(e)
    }

    /// 最後に求めた管端の面の流束（管の正の向き．単位面積あたり）と，その面の断面積．
    pub fn end_flux_value(&self, left: bool) -> (Flux, f64) {
        if left { (self.f[0], self.cfg.area[0]) } else { (self.f[self.n], self.cfg.area[self.n]) }
    }

    /// 管端の容器の値を，容積の状態にする（S-05 の手順 3）．`gamma`，`r` は容積の凍結した比熱比と気体定数，`h` はよどみの比全 enthalpy（E-V11）．
    pub fn set_end_vessel(&mut self, left: bool, e: EndConfig, gamma: f64, r: f64, h: f64) {
        let gas = Gas { gamma, r, mu: self.cfg.gas.mu, pr: self.cfg.gas.pr };
        if left {
            self.cfg.left = e;
            self.vessel[0] = Vessel { gas, h };
        } else {
            self.cfg.right = e;
            self.vessel[1] = Vessel { gas, h };
        }
    }

    /// 端のセルの体積（K-52 の下限）．
    pub fn end_cell_volume(&self, left: bool) -> f64 {
        if left { self.vol[0] } else { self.vol[self.n - 1] }
    }

    /// 反応の段（S-04 の手順 4）：セルごとに，密度と内部エネルギーを一定にして CO と NO を進める．
    /// 温度は流れの段の後の値（`primitives` で求めた値）に固定する．保存量のうち $\rho$，$\rho u$，$\rho E$ は変えない．
    fn react(&mut self, dt: f64) -> Result<(), usize> {
        let Some(rgas) = self.cfg.real.as_ref() else {
            return Ok(());
        };
        let mut made = [0.0; 2];
        for i in 0..self.n {
            let rho = self.q[0][i];
            let mut y = [0.0; NY];
            for k in 0..NY {
                y[k] = self.q[3 + k][i] / rho;
            }
            let (co0, no0) = (self.q[7][i], self.q[8][i]);
            crate::chem::react(rgas, self.temp[i], rho, &mut y, dt, &mut self.warm_eq[i]).map_err(|_| i)?; // E-R05，E-P04
            self.q[7][i] = rho * y[4];
            self.q[8][i] = rho * y[5];
            self.w[7][i] = y[4];
            self.w[8][i] = y[5];
            made[0] += (self.q[7][i] - co0) * self.vol[i];
            made[1] += (self.q[8][i] - no0) * self.vol[i];
        }
        // 途中で止めたときはステップの前に戻すので，積算は全部のセルが済んでから足す
        self.produced[0] += made[0];
        self.produced[1] += made[1];
        Ok(())
    }

    /// 時間 `t_span` だけ進める（整数回のステップ．最後の刻みは `t_span` に合わせる）．進んだ時間を返す．
    pub fn step(&mut self, t_span: f64) -> Result<f64, Error> {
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

//! 管と容積の系（段階 2a．仕様 S-05）．`docs/model/eq-volume.md` の E-V01〜E-V11，`eq-chem.md` の E-R06，E-R11，E-R12．
//!
//! いくつかの管と，流速を持たない容積を，同じ時間の刻みで進める．SSP-RK3 の各段で，容積の状態を管端の容器の値にし，
//! 管端の面の流束を 1 回だけ求めて，同じ値を向きを反転して容積に足す．このため管と容積の境で，質量，全エネルギー，
//! 各成分の量が丸めの範囲で保存する．

use crate::end::EndConfig;
use crate::flux::Prim;
use crate::gas::Gas;
use crate::pipe::{Error, Pipe, PipeConfig};
use crate::junction::{Branch, Junction, JunctionConfig, JunctionStats};
use crate::thermo::{RealGas, Warm};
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

/// 管と容積の系．
pub struct System {
    pipes: Vec<Pipe>,
    links: Vec<[Link; 2]>,
    vols: Vec<Volume>,
    juncs: Vec<Junction>,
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
}

impl System {
    /// 管（設定と初めの状態），容積（設定と初めの状態），管ごとの左と右のつなぎ先から作る．
    pub fn new(pipes: Vec<(PipeConfig, Vec<Prim>)>, volumes: Vec<(VolumeConfig, VolumeInit)>, links: Vec<[Link; 2]>) -> Result<Self, SystemError> {
        Self::with_junctions(pipes, volumes, vec![], links)
    }

    /// 合流部（S-06）も置く．
    pub fn with_junctions(pipes: Vec<(PipeConfig, Vec<Prim>)>, volumes: Vec<(VolumeConfig, VolumeInit)>, junctions: Vec<JunctionConfig>, links: Vec<[Link; 2]>) -> Result<Self, SystemError> {
        stub!();
        if pipes.is_empty() || pipes.len() != links.len() {
            return Err(SystemError::Config("管とつなぎ先の数が合わない"));
        }
        let real = pipes[0].0.real.clone();
        let gas = pipes[0].0.gas;
        let reactions = pipes[0].0.reactions && real.is_some();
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
        let mut s = System { pipes: sys_pipes, links, vols, juncs, gas, real, reactions, t: 0.0, steps: 0, stopped: None, produced: [0.0; 2], qwall: 0.0, qwall0: 0.0, produced0: [0.0; 2] };
        s.volume_states().map_err(|i| SystemError::Volume { name: s.vols[i].cfg.name.clone(), time: 0.0 })?;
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
        t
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
            }
        }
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
        self.qwall = self.qwall0;
        self.produced = self.produced0;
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
        // 容積，合流部，積算の写しを先に取る（管の begin_step が途中で失敗しても戻せるように）
        for v in self.vols.iter_mut() {
            v.q0 = v.q;
        }
        for j in self.juncs.iter_mut() {
            j.save();
        }
        self.qwall0 = self.qwall;
        self.produced0 = self.produced;
        let mut dt = dt_max;
        for i in 0..self.pipes.len() {
            match self.pipes[i].begin_step() {
                Ok(d) => dt = dt.min(d),
                // 戻すのは，このステップを始めた管（0..i．i は自分で戻した）だけ
                Err(error) => return Err(self.abort_begun(SystemError::Pipe { pipe: i, error }, i)),
            }
        }
        for (s, &(a, b, wgt)) in crate::pipe::SSP_RK3.iter().enumerate() {
            // (a) 容積の原始の量，(b) 管端の容器の値
            if let Err(i) = self.volume_states() {
                let name = self.vols[i].cfg.name.clone();
                return Err(self.abort_all(SystemError::Volume { name, time: self.t }));
            }
            self.connect();
            // 合流部を解き，枝の管端の解を管に渡す（S-06）
            for jn in 0..self.juncs.len() {
                if let Err(error) = self.juncs[jn].solve(&mut self.pipes, &self.gas, &self.real) {
                    let name = self.juncs[jn].cfg.name.clone();
                    return Err(self.abort_all(SystemError::Junction { name, error, time: self.t }));
                }
            }
            for v in self.vols.iter_mut() {
                v.k = [0.0; NQ];
                if let Some(w) = v.cfg.wall {
                    let q = w.h * w.area * (w.tw - v.st.t); // E-V10
                    v.k[1] += q;
                    self.qwall += wgt * dt * q;
                }
            }
            for i in 0..self.pipes.len() {
                if let Err(error) = self.pipes[i].stage(s, dt) {
                    return Err(self.abort_all(SystemError::Pipe { pipe: i, error }));
                }
                // (c) 管端の流束を，向きを反転して容積に足す（E-V01〜E-V03．容積へ入る向きが正）
                for side in 0..2 {
                    if let Link::Volume { index, .. } = self.links[i][side] {
                        let (f, area) = self.pipes[i].end_flux_value(side == 0);
                        let sgn = if side == 0 { -area } else { area };
                        let k = &mut self.vols[index].k;
                        k[0] += sgn * f.m; // E-V01
                        k[1] += sgn * f.e; // E-V02
                        for j in 0..NY {
                            k[2 + j] += sgn * f.y[j]; // E-V03
                        }
                    }
                }
            }
            // (d) 容積を管と同じ係数で更新する
            for v in self.vols.iter_mut() {
                for j in 0..NQ {
                    v.q[j] = a * v.q0[j] + b * (v.q[j] + dt * v.k[j]);
                }
            }
        }
        if let Err(i) = self.volume_states() {
            let name = self.vols[i].cfg.name.clone();
            return Err(self.abort_all(SystemError::Volume { name, time: self.t }));
        }
        // 反応の段（S-04 の手順 4．容積は E-R11，E-R12）
        if self.reactions {
            if let Err(i) = self.react_volumes(dt) {
                let name = self.vols[i].cfg.name.clone();
                return Err(self.abort_all(SystemError::Volume { name, time: self.t }));
            }
        }
        // 失敗しうる部分を全部の管で済ませてから，時刻を進める（途中で止めても，どの管も時刻が進んでいない）
        for i in 0..self.pipes.len() {
            if let Err(error) = self.pipes[i].finish_react(dt) {
                return Err(self.abort_all(SystemError::Pipe { pipe: i, error }));
            }
        }
        for p in self.pipes.iter_mut() {
            p.advance(dt);
        }
        self.t += dt;
        self.steps += 1;
        Ok(dt)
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

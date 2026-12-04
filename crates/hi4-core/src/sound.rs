//! 排気音と吸気音（`docs/model/eq-sound.md` の E-SN01〜E-SN03．S-28）．
//!
//! 系の計算の後に，記録した管端の質量の積算 $M_e(t)$（その端から管の外へ出た質量）から，聞く位置の音圧を求める．系の状態は読むだけ（K-132）．

use crate::system::{Link, System};

/// 音源（S-28 の手順 1 の 1）：大気につないだ管端（管の番号と，左の端か），聞く位置までの距離 [m]，入れるか．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SoundSource {
    pub pipe: usize,
    pub left: bool,
    pub r: f64,
    pub on: bool,
}

/// 音の計算の誤り．
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SoundError {
    /// 設定が正しくない（無い管，大気につないでいない端，距離や音速が正で有限でない，標本化周波数やフルスケールが正でない）
    Config(&'static str),
    /// 記録の範囲の外の時刻を求めた（端で外挿しない．S-28 の手順 2 の 4）
    OutOfRange { t: f64 },
}

/// 1 サイクルの再生の波形と，その量（S-28 の手順 3〜5）．
#[derive(Clone, Debug, Default)]
pub struct SoundCycle {
    /// 聞く位置の音圧 $p'(\tau_n)$ [Pa]（$n = 0, \dots, N-1$）と，再生の波形 $s_n$（E-SN02）
    pub p: Vec<f64>,
    pub s: Vec<f32>,
    /// 実際の標本化周波数 $N/T$ [Hz]
    pub fs: f64,
    /// 音圧の最大 $\max_n \lvert p'\rvert$ [Pa]，切った標本の数
    pub peak: f64,
    pub clipped: usize,
    /// 音圧レベル [dB]（E-SN03）：音源ごと（その音源だけを入れた値．切った音源は None）と，入れた音源の和．実効値が 0 なら None
    pub lp_each: Vec<Option<f64>>,
    pub lp: Option<f64>,
    /// 継ぎ目の段差 $\lvert p'(\tau_0 + T) - p'(\tau_0)\rvert / \max_n \lvert p'\rvert$（K-131 の量．最大が 0 なら 0）
    pub seam: f64,
}

/// 管端の質量の積算の記録と，音圧の計算（S-28 の手順 1〜5）．
#[derive(Clone, Debug)]
pub struct SoundTrack {
    /// 大気の音速 $c_0$ [m/s]
    pub c0: f64,
    pub sources: Vec<SoundSource>,
    t: Vec<f64>,
    /// 音源ごとの $M_e(t)$ [kg]（記録の初めからの積算）
    m: Vec<Vec<f64>>,
    m0: Vec<f64>,
}

/// E-SN03：音圧レベル [dB]（実効値が 0 なら None）．
pub fn level(p: &[f64]) -> Option<f64> {
    stub!();
    if p.is_empty() {
        return None;
    }
    let rms = (p.iter().map(|x| x * x).sum::<f64>() / p.len() as f64).sqrt();
    (rms > 0.0).then(|| 20.0 * (rms / 20e-6).log10()) // E-SN03
}

/// E-SN02：再生の波形（フルスケール `p_fs` で割って $\pm 1$ で切る）と，切った標本の数．
pub fn clip(p: &[f64], p_fs: f64) -> (Vec<f32>, usize) {
    stub!();
    let mut n = 0;
    let s = p
        .iter()
        .map(|&x| {
            let v = x / p_fs;
            if !(-1.0..=1.0).contains(&v) {
                n += 1;
            }
            v.clamp(-1.0, 1.0) as f32 // E-SN02
        })
        .collect();
    (s, n)
}

impl SoundTrack {
    /// 音源を確かめて記録を作る（`sys` の管端が大気（固定した容器）につないであること）．
    pub fn new(sys: &System, c0: f64, sources: Vec<SoundSource>) -> Result<Self, SoundError> {
        for s in &sources {
            if !matches!(sys.end_link(s.pipe, s.left), Some(Link::Fixed(_))) {
                return Err(SoundError::Config("音源は，ある管の大気（固定した容器）につないだ端"));
            }
        }
        Self::detached(c0, sources)
    }

    /// 系につながない記録（`push` で積算を直接足す．系の外の記録から作るときと，テスト）．
    pub fn detached(c0: f64, sources: Vec<SoundSource>) -> Result<Self, SoundError> {
        if !(c0 > 0.0 && c0.is_finite()) {
            return Err(SoundError::Config("音速は正で有限"));
        }
        if sources.iter().any(|s| !(s.r > 0.0 && s.r.is_finite())) {
            return Err(SoundError::Config("聞く位置までの距離は正で有限"));
        }
        let n = sources.len();
        Ok(SoundTrack { c0, sources, t: vec![], m: vec![vec![]; n], m0: vec![0.0; n] })
    }

    /// 管端から管の外へ出た質量の積算（管の端の流入の積算の符号を反対にしたもの．S-28 の手順 1 の 2）．
    fn outflow(sys: &System, s: &SoundSource) -> f64 {
        -sys.pipe(s.pipe).end_inflow(s.left)[0]
    }

    /// ステップの終わりの系から，時刻と音源ごとの $M_e$ を記録する（系は読むだけ）．時刻が前の記録より進んでいなければ記録しない．
    pub fn record(&mut self, sys: &System) {
        let t = sys.time();
        if self.t.last().is_some_and(|&l| t <= l) {
            return;
        }
        if self.t.is_empty() {
            self.m0 = self.sources.iter().map(|s| Self::outflow(sys, s)).collect();
        }
        self.t.push(t);
        for (k, s) in self.sources.iter().enumerate() {
            let v = Self::outflow(sys, s) - self.m0[k];
            self.m[k].push(v);
        }
    }

    /// 時刻と音源ごとの $M_e$ を直接足す（テストと，系の外の記録から作るとき）．
    pub fn push(&mut self, t: f64, m: &[f64]) {
        if self.t.last().is_some_and(|&l| t <= l) {
            return;
        }
        self.t.push(t);
        for (k, v) in m.iter().enumerate().take(self.m.len()) {
            self.m[k].push(*v);
        }
    }

    /// 記録の点の数．
    pub fn len(&self) -> usize {
        self.t.len()
    }
    pub fn is_empty(&self) -> bool {
        self.t.is_empty()
    }

    /// 補間に使う記録の点（前に残した点から `h/20` より近い点は外す．S-28 の手順 2 の 2）．
    fn nodes(&self, h: f64) -> Vec<usize> {
        let mut out: Vec<usize> = Vec::with_capacity(self.t.len());
        for (i, &t) in self.t.iter().enumerate() {
            if out.last().is_none_or(|&l| t - self.t[l] >= h / 20.0) {
                out.push(i);
            }
        }
        out
    }

    /// 音源 `k` の $M_k(t)$ を，`t` を挟む 2 点ずつの 4 点の Lagrange 補間で（S-28 の手順 2 の 1，2）．
    fn interp(&self, k: usize, nodes: &[usize], t: f64) -> Result<f64, SoundError> {
        let n = nodes.len();
        if n < 4 {
            return Err(SoundError::OutOfRange { t });
        }
        // t_j ≤ t < t_{j+1} の j（nodes の中の番号）．両側に 2 点ずつ要る
        let j = nodes.partition_point(|&i| self.t[i] <= t);
        if j < 2 || j > n - 2 {
            return Err(SoundError::OutOfRange { t });
        }
        let idx = [nodes[j - 2], nodes[j - 1], nodes[j], nodes[j + 1]];
        let mut v = 0.0;
        for a in 0..4 {
            let mut w = 1.0;
            for b in 0..4 {
                if a != b {
                    w *= (t - self.t[idx[b]]) / (self.t[idx[a]] - self.t[idx[b]]);
                }
            }
            v += w * self.m[k][idx[a]];
        }
        Ok(v)
    }

    /// 音源 `k` の $d\dot m_k/dt$ を，幅 `h` の 2 階の中心差分で（S-28 の手順 2 の 1）．
    fn d2m(&self, k: usize, nodes: &[usize], t: f64, h: f64) -> Result<f64, SoundError> {
        let (a, b, c) = (self.interp(k, nodes, t - h)?, self.interp(k, nodes, t)?, self.interp(k, nodes, t + h)?);
        Ok((a - 2.0 * b + c) / (h * h))
    }

    /// 聞く位置の時刻 `tau` の音圧を，音源ごとに（切った音源は 0）．差分の幅は `h`（E-SN01）．
    fn pressure_each(&self, nodes: &[usize], tau: f64, h: f64) -> Result<Vec<f64>, SoundError> {
        self.sources
            .iter()
            .enumerate()
            .map(|(k, s)| if s.on { Ok(self.d2m(k, nodes, tau - s.r / self.c0, h)? / (4.0 * std::f64::consts::PI * s.r)) } else { Ok(0.0) }) // E-SN01
            .collect()
    }

    /// 聞く位置の時刻 `tau` の音圧 $p'$ [Pa]（入れた音源の和．差分の幅は `h`．E-SN01）．
    pub fn pressure(&self, tau: f64, h: f64) -> Result<f64, SoundError> {
        let nodes = self.nodes(h);
        Ok(self.pressure_each(&nodes, tau, h)?.iter().sum())
    }

    /// 繰り返さない区間の音圧（測ること：回転数が変わる運転の音）：聞く位置の時刻 `tau0` から，間隔 $1/f_s$ で `n` 個の $p'$ [Pa]（E-SN01．
    /// 差分の幅も $1/f_s$．入れた音源の和）．記録の範囲の外は誤り．
    pub fn render_span(&self, tau0: f64, n: usize, fs: f64) -> Result<Vec<f64>, SoundError> {
        if !(fs > 0.0 && fs.is_finite()) {
            return Err(SoundError::Config("標本化周波数は正で有限"));
        }
        let h = 1.0 / fs;
        let nodes = self.nodes(h);
        (0..n).map(|i| Ok(self.pressure_each(&nodes, tau0 + i as f64 * h, h)?.iter().sum())).collect()
    }

    /// 1 サイクルの再生の波形（S-28 の手順 3〜5）：サイクルの初め `t_a`（音源の時刻），長さ `period`，標本化周波数 `fs`，フルスケール `p_fs`．
    /// $N = \lfloor f_s T\rceil$ とし，$T$ をちょうど $N$ 等分して，聞く位置の時刻 $\tau_n = t_a + r_{max}/c_0 + nT/N$ で求める．
    pub fn render(&self, t_a: f64, period: f64, fs: f64, p_fs: f64) -> Result<SoundCycle, SoundError> {
        if !(period > 0.0 && period.is_finite() && fs > 0.0 && fs.is_finite() && p_fs > 0.0 && p_fs.is_finite()) {
            return Err(SoundError::Config("サイクルの長さ，標本化周波数，フルスケールは正で有限"));
        }
        let n = ((fs * period).round() as usize).max(1);
        let h = period / n as f64;
        let nodes = self.nodes(h);
        let r_max = self.sources.iter().filter(|s| s.on).map(|s| s.r).fold(0.0, f64::max);
        let tau0 = t_a + r_max / self.c0;
        let ns = self.sources.len();
        let mut each = vec![Vec::with_capacity(n); ns];
        let mut p = Vec::with_capacity(n);
        for i in 0..n {
            let v = self.pressure_each(&nodes, tau0 + i as f64 * h, h)?;
            p.push(v.iter().sum::<f64>());
            for (k, x) in v.into_iter().enumerate() {
                each[k].push(x);
            }
        }
        // 繰り返したときに次に来る標本（τ_N = τ_0 + N h = τ_0 + T）
        let end: f64 = self.pressure_each(&nodes, tau0 + n as f64 * h, h)?.iter().sum();
        let (s, clipped) = clip(&p, p_fs);
        let peak = p.iter().fold(0.0f64, |a, &x| a.max(x.abs()));
        let seam = if peak > 0.0 { (end - p[0]).abs() / peak } else { 0.0 };
        let lp_each = self.sources.iter().zip(&each).map(|(s, e)| if s.on { level(e) } else { None }).collect();
        Ok(SoundCycle { lp: level(&p), p, s, fs: n as f64 / period, peak, clipped, lp_each, seam })
    }
}

//! 気筒別の燃料噴射の制御（段階 4g．仕様 S-19）．`docs/model/eq-fuel.md` の E-N04〜E-N08．

use std::collections::VecDeque;

/// 燃料の制御の設定（S-19 の手順 1）．
#[derive(Clone, Debug, PartialEq)]
pub struct FuelControl {
    /// 使うセンサの番号（`SystemParts::sensors` の中）
    pub sensor: usize,
    /// 共通の補正（E-N05）の入／切，ゲイン $k_c$（既定 0.2），上限 $c_{max}$（既定 0.25）
    pub common: bool,
    pub k_c: f64,
    pub c_max: f64,
    /// 気筒ごとの補正（E-N08．切なら E-N07）の入／切，ゲイン $k_{cyl}$（既定 0.2）
    pub per_cyl: bool,
    pub k_cyl: f64,
    /// 気筒ごとの補正を切ったまま，ずれの推定（E-N06）だけを記録する
    pub estimate: bool,
    /// 窓の遅れ $\theta_{del}$ [rad]（既定 180°．既定のセンサ，3000 rpm で測った推定）
    pub theta_del: f64,
    /// 噴射弁のばらつき $g_n$（気筒の順．空ならすべて 1）
    pub g: Vec<f64>,
}

impl Default for FuelControl {
    fn default() -> Self {
        FuelControl { sensor: 0, common: false, k_c: 0.2, c_max: 0.25, per_cyl: false, k_cyl: 0.2, estimate: false, theta_del: std::f64::consts::PI, g: vec![] }
    }
}

impl FuelControl {
    /// ずれの推定の窓を使うか（気筒ごとの補正か，推定の記録）．
    pub fn windows(&self) -> bool {
        self.per_cyl || self.estimate
    }
    /// センサを使うか．
    pub fn uses_sensor(&self) -> bool {
        self.common || self.windows()
    }
}

/// 1 サイクルの記録（S-19 の手順 5，6）：そのサイクルの目標 $\phi_t$ と $\bar\phi_s$，区切りで更新した後の $c_{com}$，$c_n$，ずれの推定 $d_n$（「無い」なら None），
/// 補正を止めたか（共通，気筒ごと）と，続けて止めたサイクルの数．
#[derive(Clone, Debug, PartialEq)]
pub struct FuelRecord {
    pub phi_t: f64,
    pub phi_s: Option<f64>,
    pub c_com: f64,
    pub c: Vec<f64>,
    pub d: Option<Vec<f64>>,
    pub held_com: bool,
    pub held_cyl: bool,
    pub run_com: usize,
    pub run_cyl: usize,
}

/// E-N05：共通の補正（1 サイクル分の更新）．上限で切る（積んだ値そのものを切るので，張り付いた間に積み過ぎない）．
pub fn common_update(c_com: f64, k_c: f64, phi_t: f64, phi_s: f64, c_max: f64) -> f64 {
    (c_com + k_c * (phi_t - phi_s)).clamp(-c_max, c_max) // E-N05
}

/// E-N06：気筒ごとのずれの推定（窓の平均の，気筒の平均からの差）．
pub fn deviations(means: &[f64]) -> Vec<f64> {
    let avg = means.iter().sum::<f64>() / means.len() as f64;
    means.iter().map(|m| m - avg).collect() // E-N06
}

/// E-N08：気筒ごとの補正（1 サイクル分の更新．平均を 0 に戻し，上限で切る．切った値が次の状態になるので，張り付いた間に積み過ぎない）．
pub fn cyl_update(c: &[f64], d: &[f64], k_cyl: f64, c_max: f64) -> Vec<f64> {
    let ct: Vec<f64> = c.iter().zip(d).map(|(c, d)| c - k_cyl * d).collect();
    let avg = ct.iter().sum::<f64>() / ct.len() as f64;
    ct.iter().map(|c| (c - avg).clamp(-c_max, c_max)).collect() // E-N08
}

/// 気筒の窓の状態：窓の中か，$\int\phi_s\,d\theta$，「無い」時間があったか，前の区切りの後に終わった窓の平均（終わっていなければ None．「無い」時間があれば Some(None)）．
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Window {
    pub on: bool,
    pub acc: f64,
    pub none: bool,
    pub done: Option<Option<f64>>,
}

/// 系の中の燃料の制御の状態．
pub(crate) struct FuelRt {
    pub cfg: FuelControl,
    pub g: Vec<f64>,
    pub c_com: f64,
    pub c: Vec<f64>,
    pub win: Vec<Window>,
    pub win0: Vec<Window>,
    pub run_com: usize,
    pub run_cyl: usize,
    pub series: VecDeque<FuelRecord>,
}

impl FuelRt {
    pub fn new(cfg: FuelControl, n: usize) -> Self {
        let g = if cfg.g.is_empty() { vec![1.0; n] } else { cfg.g.clone() };
        FuelRt { cfg, g, c_com: 0.0, c: vec![0.0; n], win: vec![Window::default(); n], win0: vec![Window::default(); n], run_com: 0, run_cyl: 0, series: VecDeque::new() }
    }
    /// E-N04 の倍率 $g_n(1 + c_{com} + c_n)$（切った補正は 0．E-N07）．
    pub fn mult(&self, n: usize) -> f64 {
        let c_com = if self.cfg.common { self.c_com } else { 0.0 };
        let c_n = if self.cfg.per_cyl { self.c[n] } else { 0.0 }; // E-N07
        self.g[n] * (1.0 + c_com + c_n) // E-N04
    }
    /// 系のサイクルの区切りの更新（S-19 の手順 3〜6）．`phi_t` はそのサイクルの目標，`phi_s` はそのサイクルの $\bar\phi_s$．
    pub fn cycle_update(&mut self, phi_t: f64, phi_s: Option<f64>) {
        let mut held_com = false;
        if self.cfg.common {
            match phi_s {
                Some(p) => {
                    self.c_com = common_update(self.c_com, self.cfg.k_c, phi_t, p, self.cfg.c_max);
                    self.run_com = 0;
                }
                None => {
                    held_com = true;
                    self.run_com += 1;
                }
            }
        }
        let mut d = None;
        let mut held_cyl = false;
        if self.cfg.windows() {
            // 前の区切りの後に，どの気筒の窓も終わり，「無い」時間が無ければ推定する（S-19 の手順 4 の 3，6 の 1）
            let means: Option<Vec<f64>> = self.win.iter().map(|w| w.done.flatten()).collect();
            d = means.map(|m| deviations(&m));
            for w in self.win.iter_mut() {
                w.done = None;
            }
            if self.cfg.per_cyl {
                match &d {
                    Some(d) => {
                        self.c = cyl_update(&self.c, d, self.cfg.k_cyl, self.cfg.c_max);
                        self.run_cyl = 0;
                    }
                    None => {
                        held_cyl = true;
                        self.run_cyl += 1;
                    }
                }
            }
        }
        if self.series.len() == crate::cylinder::N_REC {
            self.series.pop_front();
        }
        self.series.push_back(FuelRecord { phi_t, phi_s, c_com: self.c_com, c: self.c.clone(), d, held_com, held_cyl, run_com: self.run_com, run_cyl: self.run_cyl });
    }
}

//! 損失の内訳（`docs/model/eq-performance.md` の E-A09〜E-A16，E-A18〜E-A26．S-29）．
//!
//! 系が 1 サイクルに積んだ量（`LossCycle`）から，内訳（`LossRecord`）を作る．系の状態は変えない．

/// 1 サイクル（系の区切りから区切りまで）に積んだ量（S-29 の手順 3）．
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct LossCycle {
    /// 供給した燃料の発熱量 $E_f$ [J] と，液体の燃料が持ち込んだ enthalpy $\sum h_{f,l} m_{inj}$ [J]
    pub e_fuel: f64,
    pub h_liquid: f64,
    /// 行程ごとの $\sum_n \int p\,dV$ [J]：膨張，排気，吸気，圧縮
    pub strokes: [f64; 4],
    /// 軸の仕事（E-A17），摩擦の仕事 [J]
    pub w_brake: f64,
    pub w_fric: f64,
    /// 筒内の壁への熱，管と容積の壁への熱 [J]
    pub q_cyl: f64,
    pub q_pipe: f64,
    /// タービンの仕事，過給機の軸の損失 [J]
    pub w_turb: f64,
    pub w_ftc: f64,
    /// 境界（大気につないだ管端）：全 enthalpy の正味の流出 [J]，燃料の蒸気の流出 [kg]，燃料の蒸気を除く気体の化学エネルギーの流出 [J]
    pub h_out: f64,
    pub fuel_out: f64,
    pub chem_out: f64,
    /// たまったエネルギーの変化 [J]（気体と液体の燃料の全エネルギー，過給機の軸が受け取った仕事）
    pub de_stored: f64,
}

/// 1 サイクルの損失の内訳（S-29 の手順 4）．エネルギーは [J]．
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct LossRecord {
    /// 供給した燃料の発熱量 $E_f$（E-A09）
    pub e_fuel: f64,
    /// 軸の仕事 $W_b$（E-A17），摩擦 $W_f$（E-A12），過給機の軸の損失 $W_{f,tc}$（E-A18）
    pub w_brake: f64,
    pub w_fric: f64,
    pub w_ftc: f64,
    /// 筒内の壁への熱 $Q_{w,c}$（E-A13），管と容積の壁への熱 $Q_{w,p}$（E-A14）
    pub q_cyl: f64,
    pub q_pipe: f64,
    /// 排気の顕熱 $\Delta H_s$（E-A20），未燃損失のうち燃料の分 $E_{ub,f}$（E-A21）と気体の分 $E_{ub,g}$（E-A22）
    pub dh_sens: f64,
    pub e_ub_f: f64,
    pub e_ub_g: f64,
    /// 左辺と右辺の差 $\epsilon_{res}$（E-A15）
    pub eps_res: f64,
    /// 別に示す量：図示仕事 $W_i$（E-A10），ポンプ仕事 $W_p$（E-A11），タービンの仕事 $W_t$（E-A16）．
    /// `strokes` は行程ごとの $\sum_n\int p\,dV$（膨張，排気，吸気，圧縮）
    pub w_ind: f64,
    pub w_pump: f64,
    pub w_turb: f64,
    pub strokes: [f64; 4],
    /// たまったエネルギーの変化 $\Delta E_{st}$（S-29 の手順 4 の 3）
    pub de_stored: f64,
    /// 燃焼の効率，図示の効率，ガス交換の効率，機関の機械効率（E-A23〜E-A26．割る量が正でなければ None）
    pub eta_comb: Option<f64>,
    pub eta_ig: Option<f64>,
    pub eta_ge: Option<f64>,
    pub eta_me: Option<f64>,
}

impl LossRecord {
    /// 未燃損失 $E_{ub}$（E-A19）．
    pub fn e_ub(&self) -> f64 {
        self.e_ub_f + self.e_ub_g // E-A19
    }
}

/// 割る量が正で，結果が有限のときだけ値を返す．
fn ratio(num: f64, den: f64) -> Option<f64> {
    (den > 0.0 && den.is_finite() && num.is_finite()).then(|| num / den)
}

/// 積んだ量から内訳を作る．`hu_f` は燃料の蒸気の低位発熱量 [J/kg]．
pub fn breakdown(c: &LossCycle, hu_f: f64) -> LossRecord {
    stub!();
    let w_ind = c.strokes.iter().sum::<f64>(); // E-A10
    let w_pump = c.strokes[1] + c.strokes[2]; // E-A11
    let e_ub_f = c.fuel_out * hu_f; // E-A21
    let e_ub_g = c.chem_out; // E-A22
    let e_ub = e_ub_f + e_ub_g; // E-A19
    let dh_sens = c.h_out - c.h_liquid + c.e_fuel - e_ub; // E-A20
    let eps_res = c.e_fuel - (c.w_brake + c.w_fric + c.w_ftc + c.q_cyl + c.q_pipe + dh_sens + e_ub); // E-A15
    LossRecord {
        e_fuel: c.e_fuel, // E-A09
        w_brake: c.w_brake,
        w_fric: c.w_fric, // E-A12
        w_ftc: c.w_ftc,   // E-A18
        q_cyl: c.q_cyl,   // E-A13
        q_pipe: c.q_pipe, // E-A14
        dh_sens,
        e_ub_f,
        e_ub_g,
        eps_res,
        w_ind,
        w_pump,
        w_turb: c.w_turb, // E-A16
        strokes: c.strokes,
        de_stored: c.de_stored,
        eta_comb: ratio(c.e_fuel - e_ub, c.e_fuel),      // E-A23
        eta_ig: ratio(w_ind - w_pump, c.e_fuel - e_ub),  // E-A24
        eta_ge: ratio(w_ind, w_ind - w_pump),            // E-A25
        eta_me: ratio(c.w_brake, w_ind),                 // E-A26
    }
}

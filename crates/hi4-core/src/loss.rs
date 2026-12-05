//! 損失の内訳（`docs/model/eq-performance.md` の E-A09〜E-A16，E-A18〜E-A26．S-29）と，
//! 仕事で見た損失の分解（`docs/model/eq-lossbreak.md` の E-LB01〜E-LB12．S-30）．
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

/// 組成を凍結し，比熱を一定にした場合の，気筒 1 つの閉じた区間の図示仕事（E-LB04．S-30 の手順 4）：
/// 吸気弁の閉じの時点の質量 `m`，温度 `t`，$c_v$，$R$ と，体積 `v`（吸気弁の閉じ，上死点，排気弁の開き）から，断熱で上死点まで圧縮し，
/// 上死点で `e_rel` を体積を変えずに加え，断熱で排気弁の開きの体積まで膨張する．
pub fn frozen_work(m: f64, t: f64, cv: f64, r: f64, v: [f64; 3], e_rel: f64) -> f64 {
    stub!();
    let [v_ivc, v_tdc, v_evo] = v;
    let g1 = r / cv; // γ − 1
    let ta = t * (v_ivc / v_tdc).powf(g1);
    let tb = ta + e_rel / (m * cv);
    let tc = tb * (v_tdc / v_evo).powf(g1);
    m * cv * ((t - ta) + (tb - tc)) // E-LB04
}

/// 仕事で見た損失の分解（S-30 の手順 5）．図示仕事と $E_{rel}$ は 4 気筒の和 [J]．指標は，割る量が正でなければ None．
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct LossSplit {
    /// 閉じた区間の図示仕事：実際の解（E-LB01），壁への熱を 0（E-LB02），上死点での瞬間の燃焼（E-LB03），組成を凍結して比熱を一定（E-LB04）
    pub w_c1: f64,
    pub w_c3: f64,
    pub w_c4: f64,
    pub w_c5: f64,
    /// 閉じた区間に筒内で出た化学エネルギー $E_{rel}$（E-LB11）
    pub e_rel: f64,
    /// 理論サイクルの効率（E-LB09）と，そのときの比熱比（気筒の平均）
    pub eta_otto: f64,
    pub gamma: f64,
    /// 未燃損失（E-LB05），冷却損失（E-LB06），時間損失（E-LB07），実在の気体の損失（E-LB08），閉じた区間の外の仕事（E-LB12．正なら得），残り（E-LB10．弁の時期による損失を含む）
    pub d_ub: Option<f64>,
    pub d_cool: Option<f64>,
    pub d_time: Option<f64>,
    pub d_gas: Option<f64>,
    pub d_open: Option<f64>,
    pub d_rest: Option<f64>,
}

/// 図示仕事の和と，同じサイクルの損失の内訳から，分解の指標を作る．`eps_c` は圧縮比，`gamma` は吸気弁が閉じた時点の比熱比の気筒の平均．
pub fn split(w: [f64; 4], e_rel: f64, rec: &LossRecord, eps_c: f64, gamma: f64) -> LossSplit {
    stub!();
    let [w_c1, w_c3, w_c4, w_c5] = w;
    let ef = rec.e_fuel;
    let eta_otto = 1.0 - eps_c.powf(1.0 - gamma); // E-LB09
    let d_ub = ratio(w_c5, e_rel).zip(ratio(w_c5, ef)).map(|(a, b)| a - b); // E-LB05
    let d_cool = ratio(w_c3 - w_c1, ef); // E-LB06
    let d_time = ratio(w_c4 - w_c3, ef); // E-LB07
    let d_gas = ratio(w_c5 - w_c4, ef); // E-LB08
    let d_open = ratio(rec.w_ind - rec.w_pump - w_c1, ef); // E-LB12
    let d_rest = match (rec.eta_comb, rec.eta_ig, d_open, d_cool, d_time, d_gas, d_ub) {
        (Some(ec), Some(ei), Some(o), Some(c), Some(t), Some(g), Some(u)) => Some(eta_otto - (ec * ei - o + c + t + g + u)), // E-LB10
        _ => None,
    };
    LossSplit { w_c1, w_c3, w_c4, w_c5, e_rel, eta_otto, gamma, d_ub, d_cool, d_time, d_gas, d_open, d_rest }
}

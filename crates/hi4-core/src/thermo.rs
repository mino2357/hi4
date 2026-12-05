//! 6 成分の熱物性と，CO と NO を拘束した平衡（段階 1b．仕様 S-03）．
//! `docs/model/eq-thermo.md` の E-H01〜E-H07，`eq-chem.md` の E-R02（拘束した平衡）．
//!
//! 運ぶ成分（`NY = 6`）：0 未燃の空気，1 燃料の蒸気，2 既燃ガスの空気由来，3 既燃ガスの燃料由来（基底の 4 成分．和は 1），
//! 4 CO，5 NO（基底の中の内訳．質量分率）．化学種の物性は `ice_2026` の SPEC-29 と同じ値（R-06）．

use crate::NY;

/// 一般気体定数 [J/(mol·K)]．
pub const RU: f64 = 8.314462618;
/// 標準圧 [Pa]．
pub const P_STD: f64 = 1.0e5;
const T0: f64 = 298.15;
const M_C: f64 = 12.011e-3;
const M_H: f64 = 1.008e-3;
const M_O: f64 = 15.999e-3;
const M_N: f64 = 14.007e-3;

/// 10 種の並び：CO2，CO，H2O，H2，O2，N2，OH，O，H，NO．
pub const NS: usize = 10;
pub const CO2: usize = 0;
pub const CO: usize = 1;
pub const H2O: usize = 2;
pub const H2: usize = 3;
pub const O2: usize = 4;
pub const N2: usize = 5;
pub const OH: usize = 6;
pub const O: usize = 7;
pub const H: usize = 8;
pub const NO: usize = 9;

/// 化学種の元素の数（C，H，O，N）．
pub const ATOMS: [[f64; 4]; NS] = [
    [1.0, 0.0, 2.0, 0.0],
    [1.0, 0.0, 1.0, 0.0],
    [0.0, 2.0, 1.0, 0.0],
    [0.0, 2.0, 0.0, 0.0],
    [0.0, 0.0, 2.0, 0.0],
    [0.0, 0.0, 0.0, 2.0],
    [0.0, 1.0, 1.0, 0.0],
    [0.0, 0.0, 1.0, 0.0],
    [0.0, 1.0, 0.0, 0.0],
    [0.0, 0.0, 1.0, 1.0],
];

type Nasa = [[f64; 7]; 2];

/// NASA の 7 係数の多項式（低温側 200〜1000 K，高温側 1000〜6000 K．`ice_2026` の SPEC-29B の付表）．
const COEF: [Nasa; NS] = [
    [[2.35677352e+00, 8.98459677e-03, -7.12356269e-06, 2.45919022e-09, -1.43699548e-13, -4.83719697e+04, 9.90105222e+00], [4.63659493e+00, 2.74131991e-03, -9.95828531e-07, 1.60373011e-10, -9.16103468e-15, -4.90249341e+04, -1.93534855e+00]],
    [[3.57953347e+00, -6.10353680e-04, 1.01681433e-06, 9.07005884e-10, -9.04424499e-13, -1.43440860e+04, 3.50840928e+00], [3.04848583e+00, 1.35172818e-03, -4.85794075e-07, 7.88536486e-11, -4.69807489e-15, -1.42661171e+04, 6.01709790e+00]],
    [[4.19864056e+00, -2.03643410e-03, 6.52040211e-06, -5.48797062e-09, 1.77197817e-12, -3.02937267e+04, -8.49032208e-01], [2.67703787e+00, 2.97318329e-03, -7.73769690e-07, 9.44336689e-11, -4.26900959e-15, -2.98858938e+04, 6.88255571e+00]],
    [[2.34433112e+00, 7.98052075e-03, -1.94781510e-05, 2.01572094e-08, -7.37611761e-12, -9.17935173e+02, 6.83010238e-01], [2.93286579e+00, 8.26607967e-04, -1.46402335e-07, 1.54100359e-11, -6.88804432e-16, -8.13065597e+02, -1.02432887e+00]],
    [[3.78245636e+00, -2.99673415e-03, 9.84730200e-06, -9.68129508e-09, 3.24372836e-12, -1.06394356e+03, 3.65767573e+00], [3.66096083e+00, 6.56365523e-04, -1.41149485e-07, 2.05797658e-11, -1.29913248e-15, -1.21597725e+03, 3.41536184e+00]],
    [[3.53100528e+00, -1.23660987e-04, -5.02999437e-07, 2.43530612e-09, -1.40881235e-12, -1.04697628e+03, 2.96747468e+00], [2.95257626e+00, 1.39690057e-03, -4.92631691e-07, 7.86010367e-11, -4.60755321e-15, -9.23948645e+02, 5.87189252e+00]],
    [[3.99201543e+00, -2.40131752e-03, 4.61793841e-06, -3.88113333e-09, 1.36411470e-12, 3.61508056e+03, -1.03925458e-01], [2.83864607e+00, 1.10725586e-03, -2.93914978e-07, 4.20524247e-11, -2.42169092e-15, 3.94395852e+03, 5.84452662e+00]],
    [[3.16826710e+00, -3.27931884e-03, 6.64306396e-06, -6.12806624e-09, 2.11265971e-12, 2.91222592e+04, 2.05193346e+00], [2.54363697e+00, -2.73162486e-05, -4.19029520e-09, 4.95481845e-12, -4.79553694e-16, 2.92260120e+04, 4.92229457e+00]],
    [[2.50000000e+00, 0.0, 0.0, 0.0, 0.0, 2.54736599e+04, -4.46682853e-01], [2.50000286e+00, -5.65334214e-09, 3.63251723e-12, -9.19949720e-16, 7.95260746e-20, 2.54736589e+04, -4.46698494e-01]],
    [[4.21859896e+00, -4.63988124e-03, 1.10443049e-05, -9.34055507e-09, 2.80554874e-12, 9.84509964e+03, 2.28061001e+00], [3.26071234e+00, 1.19101135e-03, -4.29122646e-07, 6.94481463e-11, -4.03295681e-15, 9.92143132e+03, 6.36900518e+00]],
];

/// イソオクタンの係数（燃料の蒸気の比熱のもと）．
const ISO: Nasa = [
    [8.15737338e-01, 7.32643959e-02, 1.78300688e-05, -6.93589620e-08, 3.21629382e-11, -3.04772862e+04, 2.41509994e+01],
    [1.59899273e+01, 5.53184790e-02, -1.95267072e-05, 3.11779172e-09, -1.85312577e-13, -3.58757973e+04, -6.01161414e+01],
];

#[inline]
fn row(c: &Nasa, t: f64) -> &[f64; 7] {
    if t < 1000.0 { &c[0] } else { &c[1] }
}
/// モル比熱 $\bar c_p/\bar R$．
#[inline]
fn cp_r(c: &Nasa, t: f64) -> f64 {
    let a = row(c, t);
    a[0] + t * (a[1] + t * (a[2] + t * (a[3] + t * a[4])))
}
/// モル enthalpy $\bar h/(\bar R T)$（生成 enthalpy を含む）．
#[inline]
fn h_rt(c: &Nasa, t: f64) -> f64 {
    let a = row(c, t);
    a[0] + t * (a[1] / 2.0 + t * (a[2] / 3.0 + t * (a[3] / 4.0 + t * a[4] / 5.0))) + a[5] / t
}
/// 標準エントロピー $\bar s^\circ/\bar R$．
#[inline]
fn s_r(c: &Nasa, t: f64) -> f64 {
    let a = row(c, t);
    a[0] * t.ln() + t * (a[1] + t * (a[2] / 2.0 + t * (a[3] / 3.0 + t * a[4] / 4.0))) + a[6]
}

/// 化学種のモル質量 [kg/mol]．
/// ある温度での 10 種の無次元の量（多項式を 1 回だけ計算して，平衡と熱物性で共に使う）．
#[derive(Clone, Copy)]
struct AtT {
    /// $\bar h_j/(\bar R T)$
    h: [f64; NS],
    /// $\bar c_{p,j}/\bar R$
    cp: [f64; NS],
    /// $g_j = \bar h_j/(\bar R T) - \bar s_j^\circ/\bar R$
    g: [f64; NS],
}

/// 多項式を並べ替えた表（h/RT，s/R の係数を割っておく．コンパイル時に作る）．
const fn poly(a: &[f64; 7]) -> [f64; 12] {
    [a[0], a[1] / 2.0, a[2] / 3.0, a[3] / 4.0, a[4] / 5.0, a[5], a[1], a[2] / 2.0, a[3] / 3.0, a[4] / 4.0, a[6], 0.0]
}
const fn polys() -> [[[f64; 12]; 2]; NS] {
    let mut r = [[[0.0; 12]; 2]; NS];
    let mut j = 0;
    while j < NS {
        r[j][0] = poly(&COEF[j][0]);
        r[j][1] = poly(&COEF[j][1]);
        j += 1;
    }
    r
}
const POLY: [[[f64; 12]; 2]; NS] = polys();

impl AtT {
    #[inline]
    fn new(t: f64) -> Self {
        let (lnt, it) = (t.ln(), 1.0 / t);
        let k = if t < 1000.0 { 0 } else { 1 };
        let mut s = AtT { h: [0.0; NS], cp: [0.0; NS], g: [0.0; NS] };
        for j in 0..NS {
            let c = &POLY[j][k];
            let a = &COEF[j][k];
            let h = c[0] + t * (c[1] + t * (c[2] + t * (c[3] + t * c[4]))) + c[5] * it;
            let sr = c[0] * lnt + t * (c[6] + t * (c[7] + t * (c[8] + t * c[9]))) + c[10];
            s.h[j] = h;
            s.g[j] = h - sr;
            s.cp[j] = a[0] + t * (a[1] + t * (a[2] + t * (a[3] + t * a[4])));
        }
        s
    }
}

pub fn molar_mass(j: usize) -> f64 {
    let a = ATOMS[j];
    a[0] * M_C + a[1] * M_H + a[2] * M_O + a[3] * M_N
}

/// 6 成分の気体（拘束した平衡）．
#[derive(Clone, Debug)]
pub struct RealGas {
    /// 燃料の蒸気の擬似種の係数（イソオクタンを $M_f/M_{iso}$ 倍し，生成 enthalpy を合わせたもの）
    fuel: Nasa,
    /// 燃料の蒸気のモル質量 [kg/mol]（既定 0.110）
    pub m_f: f64,
    /// 燃料の C の数 $n$ と，H/C の比 $y$
    pub n_c: f64,
    pub y_hc: f64,
    /// 空気のモル質量 [kg/mol]
    pub m_a: f64,
    /// 低温の代数の解と，高温の平衡の解を切り替える区間 [K]
    pub t_lo: f64,
    pub t_hi: f64,
    /// 粘性係数の Sutherland の式の定数（E-F06）：基準の粘性係数 [Pa·s]，基準の温度 [K]，Sutherland の定数 [K]．Prandtl 数（壁の式）
    pub mu_ref: f64,
    pub t_mu: f64,
    pub s_mu: f64,
    pub pr: f64,
    mw: [f64; NS],
    /// 数えた回数（S-03 の測ること 2）
    count: std::cell::Cell<Counts>,
}

/// 組成を求めた回数（低温の代数の解，間，高温）と，平衡の Newton 法の反復の回数．
#[derive(Clone, Copy, Debug, Default)]
pub struct Counts {
    pub low: u64,
    pub mid: u64,
    pub high: u64,
    pub newton: u64,
    /// 拘束しない平衡（E-R01．反応の段）を解いた回数と，その Newton の反復の回数（`newton` に含む）
    pub eq: u64,
    pub eq_newton: u64,
}

/// セルごとの，平衡を解く手がかり（前の段の未定乗数）．
#[derive(Clone, Copy, Debug, Default)]
pub struct Warm {
    pub lambda: [f64; 4],
    pub valid: bool,
}

/// ある温度，密度，組成での気体の量（単位質量あたり）．
#[derive(Clone, Copy, Debug)]
pub struct Props {
    /// 比内部エネルギー [J/kg]（生成 enthalpy を含む）
    pub e: f64,
    /// 気体定数 [J/(kg·K)]
    pub r: f64,
    /// 組成を凍結した定積比熱 [J/(kg·K)]
    pub cv: f64,
    /// 10 種のモル数 [mol/kg]
    pub n: [f64; NS],
    /// 内部エネルギーの和の項の絶対値の和（丸めの上界に使う）
    pub e_abs: f64,
}

/// 熱物性の誤り（温度の逆算が区間 200〜4000 K を出た，平衡が解けない）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ThermoFail {
    OutOfRange,
    Equilibrium,
}

/// 温度の逆算の範囲 [K]（E-H01）
pub const T_MIN: f64 = 200.0;
pub const T_MAX: f64 = 4000.0;

impl Default for RealGas {
    fn default() -> Self {
        Self::new(0.110, 1.87, 44.0e6, 350.0e3)
    }
}

impl RealGas {
    /// 燃料のモル質量 $M_f$，H/C の比 $y$，液体の燃料の低位発熱量 $H_u$，気化潜熱 $h_{fg}$ から作る（SPEC-29 の A の 3）．
    pub fn new(m_f: f64, y_hc: f64, hu: f64, hfg: f64) -> Self {
        let n_c = m_f / (M_C + y_hc * M_H);
        let m_iso = 8.0 * M_C + 18.0 * M_H;
        let mut fuel = ISO;
        for r in fuel.iter_mut() {
            for a in r.iter_mut().take(5) {
                *a *= m_f / m_iso;
            }
        }
        let mw: [f64; NS] = std::array::from_fn(molar_mass);
        // 蒸気の低位発熱量が H_u + h_fg になる生成 enthalpy
        let hf = (hu + hfg) * m_f + n_c * h_rt(&COEF[CO2], T0) * RU * T0 + 0.5 * y_hc * n_c * h_rt(&COEF[H2O], T0) * RU * T0
            - (n_c + 0.25 * y_hc * n_c) * h_rt(&COEF[O2], T0) * RU * T0;
        let a6 = (hf / (RU * T0) - (h_rt(&fuel, T0) - fuel[0][5] / T0)) * T0;
        fuel[0][5] = a6;
        // 高温側は 1000 K で enthalpy が連続になるように
        let d = h_rt(&fuel, 999.999_999_9) * 999.999_999_9 - (h_rt(&[fuel[1], fuel[1]], 1000.0) * 1000.0);
        fuel[1][5] += d;
        let m_a = (2.0 * M_O + 3.76 * 2.0 * M_N) / 4.76;
        RealGas { fuel, m_f, n_c, y_hc, m_a, t_lo: 1200.0, t_hi: 1600.0, mu_ref: 1.716e-5, t_mu: 273.15, s_mu: 110.4, pr: 0.71, mw, count: Default::default() }
    }

    /// 数えた回数を返して 0 に戻す．
    pub fn take_counts(&self) -> Counts {
        self.count.take()
    }

    /// E-F06：粘性係数（Sutherland の式．空気の定数を既燃ガスにも使う）．
    #[inline]
    pub fn viscosity(&self, t: f64) -> f64 {
        self.mu_ref * (t / self.t_mu).powf(1.5) * (self.t_mu + self.s_mu) / (t + self.s_mu) // E-F06
    }

    /// 空気の気体定数（K-41）．
    pub fn r_air(&self) -> f64 {
        stub!();
        RU / self.m_a
    }
    /// 種ごとの低位発熱量（S-29 の手順 2 の 2）：10 種のモルあたりの値 $H_{u,i} M_i$ [J/mol] と，燃料の蒸気の値 $H_{u,f}$ [J/kg]．
    /// 種の 1 mol が基準の温度 $T_0$ で完全に酸化して $\mathrm{CO_2}$，$\mathrm{H_2O}$（気体），$\mathrm{N_2}$ になるときに出る熱（生成 enthalpy から）．
    /// $\mathrm{CO_2}$，$\mathrm{H_2O}$，$\mathrm{N_2}$，$\mathrm{O_2}$ は 0．燃料の蒸気は，液体の低位発熱量と蒸発潜熱の和になる（`new` の作り方）．
    pub fn heating_values(&self) -> ([f64; NS], f64) {
        let h = |c: &Nasa| h_rt(c, T0) * RU * T0;
        let (h_co2, h_h2o, h_n2, h_o2) = (h(&COEF[CO2]), h(&COEF[H2O]), h(&COEF[N2]), h(&COEF[O2]));
        let q = |hi: f64, a: [f64; 4]| hi - a[0] * h_co2 - 0.5 * a[1] * h_h2o - 0.5 * a[3] * h_n2 + (a[0] + 0.25 * a[1] - 0.5 * a[2]) * h_o2;
        let mut out = [0.0; NS];
        for (j, o) in out.iter_mut().enumerate() {
            // 完全に酸化した種は式のうえで 0（丸めを残さない）
            *o = if matches!(j, CO2 | H2O | N2 | O2) { 0.0 } else { q(h(&COEF[j]), ATOMS[j]) };
        }
        let qf = q(h(&self.fuel), [self.n_c, self.n_c * self.y_hc, 0.0, 0.0]);
        (out, qf / self.m_f)
    }

    /// 燃料の蒸気の比 enthalpy $h_f(T)$ [J/kg]（生成 enthalpy を含む．S-11 の手順 1 の 7）．
    pub fn fuel_enthalpy(&self, t: f64) -> f64 {
        RU * t * h_rt(&self.fuel, t) / self.m_f
    }

    /// 混合気（温度 `t`，密度 `rho`，組成 `y`）の中の燃料の蒸気の 1 kg あたりの部分 Gibbs エネルギー
    /// $\hat g_f = h_f(T) - T\,s_f(T, p_f)$ [J/kg]（S-11 の手順 4 の 4．`entropy` の燃料の項と同じ式）．燃料の蒸気が無ければ `None`（$\ln 0$ を作らない）．
    pub fn fuel_gibbs_partial(&self, t: f64, rho: f64, y: &[f64; NY]) -> Option<f64> {
        let nf = y[1] / self.m_f;
        if !(nf > 0.0 && nf.is_finite()) {
            return None;
        }
        // 分圧 p_f/P_STD = n_f ρ R̄ T / P_STD
        let c = rho * RU * t / P_STD;
        Some(RU * t * (h_rt(&self.fuel, t) - (s_r(&self.fuel, t) - (nf * c).ln())) / self.m_f)
    }

    /// 燃料の蒸気の気体定数（K-41）．
    pub fn r_fuel(&self) -> f64 {
        stub!();
        RU / self.m_f
    }
    /// 量論空燃比（K-41）．
    pub fn af_st(&self) -> f64 {
        stub!();
        (1.0 + self.y_hc / 4.0) * (2.0 * M_O + 3.76 * 2.0 * M_N) / (M_C + self.y_hc * M_H)
    }

    /// 単位質量あたりの元素の量 $b$（C，H，O，N）と，拘束する CO，NO の量（元素の量から作れる範囲に縮めた値と，縮めたか）．
    pub fn elements(&self, y: &[f64; NY]) -> ([f64; 4], f64, f64, bool) {
        stub!();
        let air = (y[0] + y[2]).max(0.0) / (4.76 * self.m_a);
        let bf = y[3].max(0.0) / self.m_f;
        let b = [bf * self.n_c, bf * self.n_c * self.y_hc, 2.0 * air, 2.0 * 3.76 * air];
        let mut nco = y[4].max(0.0) / self.mw[CO];
        let mut nno = y[5].max(0.0) / self.mw[NO];
        let mut clamped = false;
        if nco > b[0] {
            nco = b[0];
            clamped = true;
        }
        if nno > b[3] {
            nno = b[3];
            clamped = true;
        }
        if nco + nno > b[2] {
            let s = b[2] / (nco + nno);
            nco *= s;
            nno *= s;
            clamped = true;
        }
        // 酸素が足りないとき（炭素を全部 CO2 にできない）は，CO を作れる最小の量まで上げる：2 b_C − n_CO + n_NO ≤ b_O
        // （ちょうど最小では，水素を水にする酸素が 0 になり，平衡の未定乗数が発散するので，炭素の量の 1e-6 だけ余らせる）
        let co_min = (2.0 * b[0] + nno - b[2]).max(0.0);
        let co_min = if co_min > 0.0 { co_min + 1e-6 * b[0] } else { 0.0 };
        if nco < co_min {
            nco = co_min.min(b[0]);
            clamped = true;
        }
        (b, nco, nno, clamped)
    }

    /// 低温の代数の解（解離を無視．E-R02 の Q-13 の低温の側）．
    fn algebraic(b: &[f64; 4], nco: f64, nno: f64) -> [f64; NS] {
        let mut n = [0.0; NS];
        n[CO] = nco;
        n[NO] = nno;
        n[CO2] = (b[0] - nco).max(0.0);
        n[N2] = 0.5 * (b[3] - nno).max(0.0);
        let o_rem = (b[2] - 2.0 * n[CO2] - nco - nno).max(0.0);
        if o_rem >= 0.5 * b[1] {
            n[H2O] = 0.5 * b[1];
            n[O2] = 0.5 * (o_rem - n[H2O]);
        } else {
            n[H2O] = o_rem;
            n[H2] = 0.5 * (b[1] - 2.0 * o_rem);
        }
        n
    }

    /// 無次元の Gibbs の関数 $g_j = (\bar h_j - T\bar s_j^\circ)/(\bar R T)$．
    #[inline]
    fn g(j: usize, t: f64) -> f64 {
        h_rt(&COEF[j], t) - s_r(&COEF[j], t)
    }

    /// 拘束した平衡（E-R02）を温度と密度で解く．`fixed` は量を固定する化学種（固定しないなら負）．
    /// 元素ごとの未定乗数 $\lambda$ の Newton 法：$n_j = C\exp(\sum_i a_{ij}\lambda_i - g_j)$，$C = p^\circ/(\rho\bar R T)$．
    pub fn gibbs(&self, t: f64, rho: f64, b: &[f64; 4], fixed: &[f64; NS], warm: &mut Warm) -> Result<[f64; NS], ThermoFail> {
        stub!();
        self.gibbs_at(&AtT::new(t), t, rho, b, fixed, warm)
    }

    /// 数えた回数を書き換える（反応の段の内訳）．
    pub(crate) fn count_eq(&self, newton_before: u64) {
        let mut c = self.count.get();
        c.eq += 1;
        c.eq_newton += c.newton - newton_before;
        self.count.set(c);
    }
    pub(crate) fn newton_count(&self) -> u64 {
        self.count.get().newton
    }

    fn gibbs_at(&self, at: &AtT, t: f64, rho: f64, b: &[f64; 4], fixed: &[f64; NS], warm: &mut Warm) -> Result<[f64; NS], ThermoFail> {
        let mut bb = *b;
        for j in 0..NS {
            if fixed[j] >= 0.0 {
                for (i, x) in bb.iter_mut().enumerate() {
                    *x -= ATOMS[j][i] * fixed[j];
                }
            }
        }
        let scale = b.iter().cloned().fold(0.0, f64::max);
        let act: [bool; 4] = std::array::from_fn(|i| bb[i] > 1e-14 * scale);
        let var: [bool; NS] = std::array::from_fn(|j| fixed[j] < 0.0 && (0..4).all(|i| ATOMS[j][i] == 0.0 || act[i]));
        let lnc = (P_STD / (rho * RU * t)).ln();
        let g: [f64; NS] = std::array::from_fn(|j| if var[j] { at.g[j] } else { 0.0 });
        let cold = || -> [f64; 4] {
            // 主な化学種から初めの値を決める
            let alg = Self::algebraic(b, if fixed[CO] >= 0.0 { fixed[CO] } else { 0.0 }, if fixed[NO] >= 0.0 { fixed[NO] } else { 0.0 });
            let tiny = 1e-6 * scale;
            let ln = |j: usize| (alg[j].max(tiny)).ln() - lnc + g[j];
            let mut lam = [0.0; 4];
            lam[3] = 0.5 * ln(N2);
            let lean = alg[O2] > 0.0;
            if lean {
                lam[2] = 0.5 * ln(O2);
                lam[1] = 0.5 * (ln(H2O) - lam[2]);
            } else {
                lam[1] = 0.5 * ln(H2);
                lam[2] = ln(H2O) - 2.0 * lam[1];
            }
            lam[0] = ln(CO2) - 2.0 * lam[2];
            lam
        };
        // 前の段の未定乗数から始め，解けなければ（温度が大きく変わったときなど），主な化学種からの初めの値でやり直す
        let from_warm = warm.valid;
        for attempt in 0..2 {
            if attempt == 1 && !from_warm {
                break;
            }
            let mut lam = if attempt == 0 && from_warm { warm.lambda } else { cold() };
            let mut n = *fixed;
            for it in 0..100 {
                let mut f = [0.0; 4];
                let mut jac = [[0.0; 4]; 4];
                for j in 0..NS {
                    if !var[j] {
                        continue;
                    }
                    let mut ex = lnc - g[j];
                    for i in 0..4 {
                        ex += ATOMS[j][i] * lam[i];
                    }
                    let nj = ex.min(700.0).exp();
                    n[j] = nj;
                    for i in 0..4 {
                        if ATOMS[j][i] == 0.0 {
                            continue;
                        }
                        f[i] += ATOMS[j][i] * nj;
                        for k in 0..4 {
                            jac[i][k] += ATOMS[j][i] * ATOMS[j][k] * nj;
                        }
                    }
                }
                // 元素の釣り合いの残差が丸めの大きさ（64 u × 項の和）なら止める．量論に近い低温では，
                // 酸化側と還元側の微量の種（O2 と CO，H2）の分け方の方向の Jacobian が極端に小さく，Newton の一歩が丸めで振動して止まらないため
                let mut res_ok = true;
                for i in 0..4 {
                    let s = f[i] + bb[i];
                    f[i] -= bb[i];
                    if act[i] && f[i].abs() > 64.0 * f64::EPSILON * s {
                        res_ok = false;
                    }
                }
                if res_ok {
                    let mut c = self.count.get();
                    c.newton += it as u64 + 1;
                    self.count.set(c);
                    for j in 0..NS {
                        if !var[j] && fixed[j] < 0.0 {
                            n[j] = 0.0;
                        }
                    }
                    warm.lambda = lam;
                    warm.valid = true;
                    return Ok(n);
                }
                // 有効な元素だけの連立 1 次方程式
                let mut m = [[0.0; 5]; 4];
                let mut k_ = [0usize; 4];
                let mut na = 0;
                for (i, &a) in act.iter().enumerate() {
                    if a {
                        k_[na] = i;
                        na += 1;
                    }
                }
                for r in 0..na {
                    for c in 0..na {
                        m[r][c] = jac[k_[r]][k_[c]];
                    }
                    m[r][na] = -f[k_[r]];
                }
                let Some(d) = solve(&mut m, na) else { break };
                let dmax = d.iter().take(na).fold(0.0_f64, |a, x| a.max(x.abs()));
                let w = if dmax > 2.0 { 2.0 / dmax } else { 1.0 };
                for r in 0..na {
                    lam[k_[r]] += w * d[r];
                }
                // 止める条件：Newton の一歩が 1e-8 以下．このとき，一歩を n に 1 次で乗せた値
                // $n_j (1 + \sum_i a_{ij}\delta_i)$ の誤差は一歩の 2 乗の大きさ（1e-16 以下）で，もう一度指数を計算した値と丸めの大きさで同じ
                if dmax <= 1e-8 {
                    let mut c = self.count.get();
                    c.newton += it as u64 + 1;
                    self.count.set(c);
                    let mut dl = [0.0; 4];
                    for r in 0..na {
                        dl[k_[r]] = d[r];
                    }
                    for j in 0..NS {
                        if var[j] {
                            let mut x = 0.0;
                            for i in 0..4 {
                                x += ATOMS[j][i] * dl[i];
                            }
                            n[j] *= 1.0 + x;
                        } else if fixed[j] < 0.0 {
                            n[j] = 0.0;
                        }
                    }
                    warm.lambda = lam;
                    warm.valid = true;
                    return Ok(n);
                }
            }
        }
        warm.valid = false;
        Err(ThermoFail::Equilibrium)
    }

    /// 組成を凍結した混合気（10 種のモル数 `n` [mol/kg] と燃料の蒸気 `nf` [mol/kg]）の，温度 `t` での比 enthalpy [J/kg] と，
    /// 圧力と混合の項を除いた比エントロピー $\sum_j n_j \bar s_j^\circ(T)$ [J/(kg·K)]（S-20 の手順 4 の 2．コンプレッサの等エントロピーの圧縮）．
    pub fn frozen_hs(&self, n: &[f64; NS], nf: f64, t: f64) -> (f64, f64) {
        let at = AtT::new(t);
        let (mut h, mut s) = (0.0, 0.0);
        for j in 0..NS {
            h += n[j] * at.h[j];
            s += n[j] * (at.h[j] - at.g[j]);
        }
        if nf > 0.0 {
            h += nf * h_rt(&self.fuel, t);
            s += nf * s_r(&self.fuel, t);
        }
        (RU * t * h, RU * s)
    }

    /// 温度と密度での組成（10 種のモル数 [mol/kg]）．低温は代数，高温は平衡，その間は 3 次式で混ぜる．
    pub fn composition(&self, t: f64, rho: f64, y: &[f64; NY], warm: &mut Warm) -> Result<[f64; NS], ThermoFail> {
        self.composition_at(&AtT::new(t), t, rho, y, warm)
    }

    fn composition_at(&self, at: &AtT, t: f64, rho: f64, y: &[f64; NY], warm: &mut Warm) -> Result<[f64; NS], ThermoFail> {
        let (b, nco, nno, _) = self.elements(y);
        let alg = Self::algebraic(&b, nco, nno);
        let mut c = self.count.get();
        if t <= self.t_lo {
            c.low += 1;
            self.count.set(c);
            return Ok(alg);
        }
        if t >= self.t_hi { c.high += 1 } else { c.mid += 1 }
        self.count.set(c);
        let mut fixed = [-1.0; NS];
        fixed[CO] = nco;
        fixed[NO] = nno;
        let eq = self.gibbs_at(at, t, rho, &b, &fixed, warm)?;
        if t >= self.t_hi {
            return Ok(eq);
        }
        let tau = (t - self.t_lo) / (self.t_hi - self.t_lo);
        let w = tau * tau * (3.0 - 2.0 * tau);
        Ok(std::array::from_fn(|j| (1.0 - w) * alg[j] + w * eq[j]))
    }

    /// 温度，密度，組成での量（E-H01 の左辺，E-H02，E-H04）．
    pub fn props(&self, t: f64, rho: f64, y: &[f64; NY], warm: &mut Warm) -> Result<Props, ThermoFail> {
        stub!();
        if t <= self.t_lo {
            // 低温：組成は代数の解（温度に依らない）．平衡を解かないので，Gibbs の関数は要らない
            let (b, nco, nno, _) = self.elements(y);
            return Ok(self.props_low(t, y, &Self::algebraic(&b, nco, nno)));
        }
        let at = AtT::new(t);
        let n = self.composition_at(&at, t, rho, y, warm)?;
        let yf = y[1].max(0.0);
        let (mut e, mut cv) = if yf > 0.0 {
            (yf * (h_rt(&self.fuel, t) - 1.0) * RU * t / self.m_f, yf * (cp_r(&self.fuel, t) - 1.0) * RU / self.m_f)
        } else {
            (0.0, 0.0)
        };
        let mut nt = 0.0;
        let mut e_abs = e.abs();
        for j in 0..NS {
            if n[j] != 0.0 {
                let ej = n[j] * (at.h[j] - 1.0) * RU * t;
                e += ej;
                e_abs += ej.abs();
                cv += n[j] * (at.cp[j] - 1.0) * RU;
                nt += n[j];
            }
        }
        Ok(Props { e, r: RU * nt + yf * RU / self.m_f, cv, n, e_abs })
    }

    /// 低温（$T \le T_{lo}$）の量：組成 `alg`（代数の解）を与えて，使う種の $h$ と $c_p$ の多項式だけを計算する．
    /// 式と足す順は `props` と同じ（値はビットまで同じ）．
    #[inline]
    fn props_low(&self, t: f64, y: &[f64; NY], alg: &[f64; NS]) -> Props {
        let mut c = self.count.get();
        c.low += 1;
        self.count.set(c);
        let yf = y[1].max(0.0);
        let (mut e, mut cv) = if yf > 0.0 {
            (yf * (h_rt(&self.fuel, t) - 1.0) * RU * t / self.m_f, yf * (cp_r(&self.fuel, t) - 1.0) * RU / self.m_f)
        } else {
            (0.0, 0.0)
        };
        let (it, k) = (1.0 / t, if t < 1000.0 { 0 } else { 1 });
        let mut nt = 0.0;
        let mut e_abs = e.abs();
        for j in 0..NS {
            if alg[j] != 0.0 {
                let (c, a) = (&POLY[j][k], &COEF[j][k]);
                let h = c[0] + t * (c[1] + t * (c[2] + t * (c[3] + t * c[4]))) + c[5] * it;
                let cp = a[0] + t * (a[1] + t * (a[2] + t * (a[3] + t * a[4])));
                let ej = alg[j] * (h - 1.0) * RU * t;
                e += ej;
                e_abs += ej.abs();
                cv += alg[j] * (cp - 1.0) * RU;
                nt += alg[j];
            }
        }
        Props { e, r: RU * nt + yf * RU / self.m_f, cv, n: *alg, e_abs }
    }

    /// 比エントロピー [J/(kg·K)]（拘束した平衡の組成の 10 種と燃料の蒸気の，分圧での標準エントロピーの和．S-08 の手順 5 の 10）．
    pub fn entropy(&self, t: f64, rho: f64, y: &[f64; NY], warm: &mut Warm) -> Result<f64, ThermoFail> {
        let at = AtT::new(t);
        let n = self.composition_at(&at, t, rho, y, warm)?;
        let nf = y[1].max(0.0) / self.m_f;
        // 分圧 x_j p = n_j ρ R̄ T（全圧 p = ρ R̄ n_t T）
        let c = rho * RU * t / P_STD;
        let mut s = 0.0;
        for j in 0..NS {
            if n[j] > 0.0 {
                s += n[j] * ((at.h[j] - at.g[j]) - (n[j] * c).ln());
            }
        }
        if nf > 0.0 {
            s += nf * (s_r(&self.fuel, t) - (nf * c).ln());
        }
        Ok(RU * s)
    }

    /// 比 enthalpy $h = e + RT$．
    pub fn enthalpy(&self, t: f64, rho: f64, y: &[f64; NY], warm: &mut Warm) -> Result<f64, ThermoFail> {
        let p = self.props(t, rho, y, warm)?;
        Ok(p.e + p.r * t)
    }

    /// E-H01：温度の逆算（凍結した $c_v$ を傾きにした挟み込みの Newton 法と割線法）．
    /// 区間 200〜4000 K の端は，そこへ寄ったときだけ調べる（端で平衡を解くと，セルの手がかり `warm` が遠い温度の値になるため）．
    pub fn temperature(&self, rho: f64, e: f64, y: &[f64; NY], t_guess: f64, warm: &mut Warm) -> Result<(f64, Props), ThermoFail> {
        stub!();
        let (mut lo, mut hi) = (T_MIN, T_MAX);
        // 端の符号を確かめたか（e は温度に単調に増えるので，内側で符号が変われば根は内側にある）
        let (mut lo_ok, mut hi_ok) = (false, false);
        let mut t = if t_guess > lo && t_guess < hi { t_guess } else { 1000.0 };
        let mut prev: Option<(f64, f64)> = None;
        let (b, nco, nno, _) = self.elements(y);
        let alg = Self::algebraic(&b, nco, nno);
        // 高温（平衡を解く範囲）で，前の段の未定乗数があれば，温度と未定乗数を 1 つの Newton 法で同時に解く．
        // 止まらなければ（温度が範囲の境を越える，丸めで振動する，など），下の挟み込みの形でやり直す
        if t > self.t_lo && warm.valid {
            if let Some(r) = self.temperature_joint(rho, e, y, t, &b, nco, nno, &alg, warm) {
                return Ok(r);
            }
        }
        for _ in 0..100 {
            let p = if t <= self.t_lo { self.props_low(t, y, &alg) } else { self.props(t, rho, y, warm)? };
            let fv = p.e - e;
            // 止める条件：残差が内部エネルギーの和の丸めの大きさ（32 u × 項の絶対値の和）以下か，挟んだ区間が温度の 4 u 以下
            if fv.abs() <= 32.0 * f64::EPSILON * p.e_abs {
                return Ok((t, p));
            }
            if fv > 0.0 {
                hi = t;
                hi_ok = true;
            } else {
                lo = t;
                lo_ok = true;
            }
            if hi - lo <= 4.0 * f64::EPSILON * t {
                return if lo_ok && hi_ok { Ok((t, p)) } else { Err(ThermoFail::OutOfRange) };
            }
            let slope = match prev {
                Some((tp, fp)) if (t - tp).abs() > 0.0 => ((fv - fp) / (t - tp)).max(p.cv),
                _ => p.cv,
            };
            prev = Some((t, fv));
            let tn = t - fv / slope;
            t = if tn > lo && tn < hi {
                tn
            } else if tn <= lo && !lo_ok {
                // 下の端を越える：端の値で符号を確かめる
                let pl = self.props(T_MIN, rho, y, warm)?;
                if pl.e - e > 0.0 {
                    return Err(ThermoFail::OutOfRange);
                }
                lo_ok = true;
                0.5 * (lo + hi)
            } else if tn >= hi && !hi_ok {
                let mut w = *warm;
                let ph = self.props(T_MAX, rho, y, &mut w)?;
                if ph.e - e < 0.0 {
                    return Err(ThermoFail::OutOfRange);
                }
                hi_ok = true;
                0.5 * (lo + hi)
            } else {
                0.5 * (lo + hi)
            };
        }
        Err(ThermoFail::OutOfRange)
    }

    /// E-H01 と E-R02 を同時に解く：未知数は温度 $T$ と，有効な元素の未定乗数 $\lambda_i$．式は，元素の釣り合い $\sum_j a_{ij} n_j = b_i$ と，
    /// 内部エネルギー $e(T, n) = e$．$n_j = \exp(\ln c - g_j + \sum_i a_{ij}\lambda_i)$ なので，$\partial \ln n_j/\partial T = (\bar h_j/(\bar R T) - 1)/T$．
    /// 混ぜる範囲（$T_{lo} \lt T \lt T_{hi}$）は，代数の解との混ぜ方の重み $w(T)$ とその微分を入れる．
    /// 止める条件は，別々に解く形と同じ（元素の釣り合いの残差が 64 u × 項の和，内部エネルギーの残差が 32 u × 項の絶対値の和）．
    /// 12 回で止まらないか，温度が平衡を解く範囲を出たら `None`（呼ぶ側が，挟み込みの形で解く）．`warm` は，解けたときだけ書き換える．
    #[allow(clippy::too_many_arguments)]
    fn temperature_joint(&self, rho: f64, e: f64, y: &[f64; NY], t_guess: f64, b: &[f64; 4], nco: f64, nno: f64, alg: &[f64; NS], warm: &mut Warm) -> Option<(f64, Props)> {
        let mut fixed = [-1.0; NS];
        fixed[CO] = nco;
        fixed[NO] = nno;
        let mut bb = *b;
        for j in 0..NS {
            if fixed[j] >= 0.0 {
                for (i, x) in bb.iter_mut().enumerate() {
                    *x -= ATOMS[j][i] * fixed[j];
                }
            }
        }
        let scale = b.iter().cloned().fold(0.0, f64::max);
        let act: [bool; 4] = std::array::from_fn(|i| bb[i] > 1e-14 * scale);
        let var: [bool; NS] = std::array::from_fn(|j| fixed[j] < 0.0 && (0..4).all(|i| ATOMS[j][i] == 0.0 || act[i]));
        let mut k_ = [0usize; 4];
        let mut na = 0;
        for (i, &a) in act.iter().enumerate() {
            if a {
                k_[na] = i;
                na += 1;
            }
        }
        let yf = y[1].max(0.0);
        let (mut t, mut lam) = (t_guess, warm.lambda);
        for it in 0..12 {
            if !(t > self.t_lo && t < T_MAX) {
                return None;
            }
            let at = AtT::new(t);
            let lnc = (P_STD / (rho * RU * t)).ln();
            let (w, dw) = if t >= self.t_hi {
                (1.0, 0.0)
            } else {
                let d = self.t_hi - self.t_lo;
                let tau = (t - self.t_lo) / d;
                (tau * tau * (3.0 - 2.0 * tau), 6.0 * tau * (1.0 - tau) / d)
            };
            // 元素の釣り合い（残差 f，λ の微分 jac，T の微分 ft）と，内部エネルギー（値 en，λ の微分 gl，T の微分 gt）
            let (mut f, mut jac, mut ft, mut gl) = ([0.0; 4], [[0.0; 4]; 4], [0.0; 4], [0.0; 4]);
            let (mut en, mut cv) = if yf > 0.0 {
                (yf * (h_rt(&self.fuel, t) - 1.0) * RU * t / self.m_f, yf * (cp_r(&self.fuel, t) - 1.0) * RU / self.m_f)
            } else {
                (0.0, 0.0)
            };
            let (mut e_abs, mut nt, mut gt) = (en.abs(), 0.0, 0.0);
            let mut n = [0.0; NS];
            for j in 0..NS {
                let u = (at.h[j] - 1.0) * RU * t;
                let nj = if var[j] {
                    let mut ex = lnc - at.g[j];
                    for i in 0..4 {
                        ex += ATOMS[j][i] * lam[i];
                    }
                    let ne = ex.min(700.0).exp();
                    let dn_dt = ne * (at.h[j] - 1.0) / t;
                    for i in 0..4 {
                        if ATOMS[j][i] == 0.0 {
                            continue;
                        }
                        f[i] += ATOMS[j][i] * ne;
                        ft[i] += ATOMS[j][i] * dn_dt;
                        gl[i] += u * w * ATOMS[j][i] * ne;
                        for k in 0..4 {
                            jac[i][k] += ATOMS[j][i] * ATOMS[j][k] * ne;
                        }
                    }
                    gt += u * (dw * (ne - alg[j]) + w * dn_dt);
                    (1.0 - w) * alg[j] + w * ne
                } else if fixed[j] >= 0.0 {
                    // CO と NO：代数の解も平衡も同じ値（与えた量）
                    (1.0 - w) * alg[j] + w * fixed[j]
                } else {
                    // 元素が無くて動かせない種：平衡の側は 0
                    gt -= u * dw * alg[j];
                    (1.0 - w) * alg[j]
                };
                n[j] = nj;
                if nj != 0.0 {
                    let ej = nj * u;
                    en += ej;
                    e_abs += ej.abs();
                    cv += nj * (at.cp[j] - 1.0) * RU;
                    nt += nj;
                }
            }
            gt += cv;
            let g = en - e;
            let mut ok = g.abs() <= 32.0 * f64::EPSILON * e_abs;
            for i in 0..4 {
                let sum = f[i] + bb[i];
                f[i] -= bb[i];
                if act[i] && f[i].abs() > 64.0 * f64::EPSILON * sum {
                    ok = false;
                }
            }
            if !(g.is_finite() && gt.is_finite()) {
                return None;
            }
            if ok {
                let mut c = self.count.get();
                c.newton += it as u64 + 1;
                if t >= self.t_hi { c.high += 1 } else { c.mid += 1 }
                self.count.set(c);
                warm.lambda = lam;
                warm.valid = true;
                return Some((t, Props { e: en, r: RU * nt + yf * RU / self.m_f, cv, n, e_abs }));
            }
            // (na + 1) 元の連立 1 次方程式：[jac ft; gl gt] [dλ; dT] = −[f; g]
            let mut m = [[0.0; 6]; 5];
            for r in 0..na {
                for c in 0..na {
                    m[r][c] = jac[k_[r]][k_[c]];
                }
                m[r][na] = ft[k_[r]];
                m[r][na + 1] = -f[k_[r]];
            }
            for c in 0..na {
                m[na][c] = gl[k_[c]];
            }
            m[na][na] = gt;
            m[na][na + 1] = -g;
            let d = solve5(&mut m, na + 1)?;
            // 一歩の大きさの制限：未定乗数は 2，温度は 200 K まで
            let dmax = d.iter().take(na).fold(0.0_f64, |a, x| a.max(x.abs()));
            let mut ws = if dmax > 2.0 { 2.0 / dmax } else { 1.0 };
            if (ws * d[na]).abs() > 200.0 {
                ws = 200.0 / d[na].abs();
            }
            for r in 0..na {
                lam[k_[r]] += ws * d[r];
            }
            t += ws * d[na];
        }
        None
    }

    /// 圧力と密度からの温度（面の状態）．低温の代数の解では $R$ が一定なので反復しない．
    /// 高温は $G(T) = T - p/(\rho R(T))$ の根を割線法で求める（初めの一歩は不動点の反復）．
    pub fn temperature_p(&self, rho: f64, p: f64, y: &[f64; NY], t_guess: f64, warm: &mut Warm) -> Result<(f64, Props), ThermoFail> {
        stub!();
        let (b, nco, nno, _) = self.elements(y);
        let alg = Self::algebraic(&b, nco, nno);
        let r_alg = RU * alg.iter().sum::<f64>() + y[1].max(0.0) * RU / self.m_f;
        let t0 = p / (rho * r_alg);
        if !(T_MIN..=T_MAX).contains(&t0) {
            return Err(ThermoFail::OutOfRange);
        }
        if t0 <= self.t_lo {
            return Ok((t0, self.props_low(t0, y, &alg)));
        }
        let mut t = if t_guess > T_MIN && t_guess < T_MAX { t_guess } else { t0 };
        let mut prev: Option<(f64, f64)> = None;
        for _ in 0..60 {
            let pr = self.props(t, rho, y, warm)?;
            let gv = t - p / (rho * pr.r);
            if gv.abs() <= 1e-12 * t {
                return Ok((t, pr));
            }
            let tn = match prev {
                Some((tp, gp)) if gv != gp => t - gv * (t - tp) / (gv - gp),
                _ => t - gv,
            };
            prev = Some((t, gv));
            if !(tn > T_MIN && tn < T_MAX) {
                return Err(ThermoFail::OutOfRange);
            }
            t = tn;
        }
        Err(ThermoFail::OutOfRange)
    }
}

/// ガウスの消去法（部分ピボット．5 元まで）．`m` は拡大係数行列（`n` 行）．
fn solve5(m: &mut [[f64; 6]; 5], n: usize) -> Option<[f64; 5]> {
    for c in 0..n {
        let p = (c..n).max_by(|&a, &b| m[a][c].abs().total_cmp(&m[b][c].abs()))?;
        if m[p][c].abs() < 1e-300 || !m[p][c].is_finite() {
            return None;
        }
        m.swap(c, p);
        for r in c + 1..n {
            let f = m[r][c] / m[c][c];
            for k in c..=n {
                m[r][k] -= f * m[c][k];
            }
        }
    }
    let mut x = [0.0; 5];
    for r in (0..n).rev() {
        let mut s = m[r][n];
        for k in r + 1..n {
            s -= m[r][k] * x[k];
        }
        x[r] = s / m[r][r];
    }
    Some(x)
}

/// ガウスの消去法（部分ピボット）．`m` は拡大係数行列（`n` 行）．
fn solve(m: &mut [[f64; 5]; 4], n: usize) -> Option<[f64; 4]> {
    for c in 0..n {
        let p = (c..n).max_by(|&a, &b| m[a][c].abs().total_cmp(&m[b][c].abs()))?;
        if m[p][c].abs() < 1e-300 || !m[p][c].is_finite() {
            return None;
        }
        m.swap(c, p);
        for r in c + 1..n {
            let f = m[r][c] / m[c][c];
            for k in c..=n {
                m[r][k] -= f * m[c][k];
            }
        }
    }
    let mut x = [0.0; 4];
    for r in (0..n).rev() {
        let mut s = m[r][n];
        for k in r + 1..n {
            s -= m[r][k] * x[k];
        }
        x[r] = s / m[r][r];
    }
    Some(x)
}

/// 平衡の関係の確かめ（K-74）に使う：化学種の無次元の Gibbs の関数．
pub fn gibbs_rt(j: usize, t: f64) -> f64 {
    RealGas::g(j, t)
}

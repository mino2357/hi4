//! 筒内の気体（段階 3a．仕様 S-08）．`docs/model/eq-zone.md` の E-Z01〜E-Z05，E-Z07〜E-Z10，E-Z12，E-Z13．
//!
//! 状態量は，ゾーンごとの質量と成分の質量，筒内の全内部エネルギー $U = U_u + U_b$，未燃部のエントロピー $S_u$（2 ゾーンのときだけ）．
//! $U$ の右辺は $-p\,dV/dt$ ＋ 弁を通る全 enthalpy（＋ 熱）なので，ゾーンの体積の分け方によらず全エネルギーが丸めの範囲で保存する．
//! 2 ゾーンのとき，共通の圧力 $p$ は状態量から代数的に求める（$S_u$ と $p$ から $T_u$，$U - U_u$ から $T_b$，$V_u + V_b = V$）．

use crate::engine::{Geometry, Valve, CYCLE};
use crate::gas::Gas;
use crate::thermo::{RealGas, ThermoFail, Warm};
use crate::NY;

/// 気筒の設定．
#[derive(Clone, Debug)]
pub struct CylinderConfig {
    pub name: String,
    pub geom: Geometry,
    /// 気筒の位相 $\Delta_n$ [rad]（E-K03．$\theta_n = \theta - \Delta_n$）
    pub offset: f64,
    pub intake: Valve,
    pub exhaust: Valve,
    /// 燃焼（S-09）．`None` なら燃やさない
    pub combustion: Option<Combustion>,
    /// 筒内の壁の熱（Woschni．S-09）．`None` なら断熱
    pub wall: Option<CylinderWall>,
    /// 直噴（S-11）．`None` なら噴かない（予混合）
    pub injection: Option<Injection>,
}

/// 直噴の設定（S-11 の手順 1．既定は `ice_2026` の SPEC-30 から．推定）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Injection {
    /// 噴射の始まり（気筒のクランク角 [rad]．燃焼の上死点が 0．既定 440°＝吸気上死点後 80°），期間 [rad]（既定 40°）
    pub theta_inj: f64,
    pub dtheta_inj: f64,
    /// 1 サイクルの噴射量 [kg]
    pub m_inj: f64,
    /// 気化の時定数 [s]（既定 1.5 ms．正），液体の温度 [K]（既定 300），蒸発潜熱 [J/kg]（既定 350 kJ/kg）
    pub tau_ev: f64,
    pub t_l: f64,
    pub h_fg: f64,
    /// 目標の当量比（S-15 の手順 3．E-N03，E-N04）．`Some` なら，噴射の始まりの時点で，最も新しい吸気弁の閉じの筒内の未燃の空気から噴射量を決める（`m_inj` は使わない）
    pub phi_target: Option<f64>,
}

impl Default for Injection {
    fn default() -> Self {
        Injection { theta_inj: 440f64.to_radians(), dtheta_inj: 40f64.to_radians(), m_inj: 0.0, tau_ev: 1.5e-3, t_l: 300.0, h_fg: 350.0e3, phi_target: None }
    }
}

/// E-I02：噴射の質量流量 [kg/s]．`on` は噴射の期間の中か（ステップの初めの角度で決めたもの）．逆に回る段では 0．
pub fn injection_rate(inj: &Injection, on: bool, omega: f64) -> f64 {
    if !on {
        return 0.0;
    }
    inj.m_inj / inj.dtheta_inj * omega.max(0.0) // E-I02
}

/// 燃焼を与えた形に固定する（S-30 の手順 3．損失の分解の計算し直しだけが使う．角度は圧縮上死点からの角度 [rad]）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ForcedBurn {
    /// 燃焼の始まり $\theta_s$ と期間 $\Delta\theta_b$ を与える（その場の状態から求め直さない．場合 3）
    Wiebe { theta_s: f64, dtb: f64 },
    /// 上死点で，割合 $\eta_b$ の未燃部を，体積と内部エネルギーを変えずに既燃部へ移し，すぐに 1 ゾーンに混ぜる（場合 4）
    Tdc { eta_b: f64 },
}

/// 燃焼の設定（S-09 の手順 7．既定は `Combustion::default`）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Combustion {
    /// 点火時期（圧縮上死点からの角度 [rad]．上死点の前は負）
    pub ignition: f64,
    /// Wiebe 関数の定数，期間と着火遅れの定数
    pub a_w: f64,
    pub m_w: f64,
    pub c_b: f64,
    pub c_d: f64,
    /// 層流燃焼速度（Metghalchi と Keck．イソオクタン）[m/s]，基準の温度 [K]，圧力 [Pa]
    pub b_m: f64,
    pub b_2: f64,
    pub phi_m: f64,
    pub t_ref: f64,
    pub p_ref: f64,
    /// 種を作る Wiebe の燃えた割合（これに達したステップの初めに，その時点の x_b の大きさの種を作る．S-09 の手順 2．既定 1e-3）
    pub seed: f64,
    /// 層流燃焼速度の固定の値 [m/s]（S-10 の手順 4．`None` なら E-X07．0 はそのサイクルを失火にする）
    pub s_l_fixed: Option<f64>,
    /// 燃料のオクタン価（既定 95），自着火の遅れの倍率 $C_{ig}$（既定 1）（S-12 の手順 7）
    pub octane: f64,
    pub c_ig: f64,
    /// ノックの指標を数える区切りの，燃えた割合 $x_K$（E-Q02．$0 < x_K \le 1$．既定 1＝燃焼の終わりまで．S-12 の手順 1 の 2）
    pub x_k: f64,
    /// 点火時期の制御（S-12 の手順 4〜6）．`None` なら `ignition` に固定
    pub control: Option<IgnitionControl>,
    /// 燃焼を与えた形に固定する（S-30．既定は `None`：燃焼の式で決める）
    pub forced: Option<ForcedBurn>,
}

/// 点火時期の制御の設定（S-12 の手順 4〜7．角度は圧縮上死点からの角度 [rad]．上死点の前は負）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IgnitionControl {
    /// 燃えた割合 50 % の目標の角度（MBT．既定 上死点後 8°），点火時期が合ったとみなす幅 δθ_ign（既定 0.5°）
    pub theta50: f64,
    pub dth: f64,
    /// 区間を開く刻み（遅角 2°，進角 1°），余裕の判定（I_K,e が 0.5 より小さいサイクルが 3 つ続く）
    pub d_ret: f64,
    pub d_adv: f64,
    pub margin: f64,
    pub n_margin: u32,
    /// 点火時期の上下限（既定 上死点前 40°，上死点後 20°）
    pub th_min: f64,
    pub th_max: f64,
}

impl Default for IgnitionControl {
    fn default() -> Self {
        let d = |x: f64| x.to_radians();
        IgnitionControl { theta50: d(8.0), dth: d(0.5), d_ret: d(2.0), d_adv: d(1.0), margin: 0.5, n_margin: 3, th_min: d(-40.0), th_max: d(20.0) }
    }
}

/// 点火時期の制御の状態（S-12 の手順 4，5）：MBT の推定，ノックした時期の最も遅いもの θ_K とノックしなかった時期の最も進んだもの θ_S（角度と ln I_K,e），余裕の続いた数．
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct IgnState {
    pub mbt: Option<f64>,
    pub k: Option<(f64, f64)>,
    pub s: Option<(f64, f64)>,
    pub n_small: u32,
    /// ノックの区間を進角の側へ開いた後か（そのときだけ θ_S から進角の刻みずつ MBT へ戻る．一度もノックしていなければ MBT へ直に行く）
    pub advancing: bool,
    /// θ_K を最後にノックで確かめてからのサイクルの数と，収束した区間の θ_K を確かめ済みか（古い θ_K に張り付かないための試し直し）
    pub k_age: u32,
    pub k_verified: bool,
}

/// 1 サイクルの観測（S-12 の手順 3）：今の指令，実際の点火時期，燃えた割合 50 % の角度（届かなければ None），燃焼の終わりの指標，燃えたか（失火でも遅れでもない）．
#[derive(Clone, Copy, Debug)]
pub struct KnockObs {
    pub cmd: f64,
    pub theta_ign: f64,
    pub theta_50: Option<f64>,
    pub ik_e: f64,
    pub burned: bool,
}

/// E-Q03：次のサイクルの点火時期（MBT とノックの限界のうち遅い方）．状態 `st` を更新し，上下限の中の値を返す（NaN を返さない）．
pub fn ignition_update(c: &IgnitionControl, st: &mut IgnState, o: &KnockObs) -> f64 {
    // 燃えたサイクルで，50 % に届き，値が有限のときだけ更新する（S-12 の手順 4 の 3）
    if let (true, Some(t50)) = (o.burned && o.ik_e.is_finite() && o.ik_e >= 0.0 && o.theta_ign.is_finite(), o.theta_50.filter(|x| x.is_finite())) {
        st.mbt = Some((o.theta_ign + (c.theta50 - t50)).clamp(c.th_min, c.th_max));
        let (th, l) = (o.theta_ign, o.ik_e.max(1e-300).ln());
        st.k_age = st.k_age.saturating_add(1);
        if o.ik_e >= 1.0 {
            // ノックした：ノックしないはずの端より遅ければ，その端を捨てる（区間を作り直す）
            if st.s.is_some_and(|(s, _)| th >= s) {
                st.s = None;
            }
            st.k = Some(match st.k {
                Some((k, lk)) if k > th => (k, lk),
                _ => {
                    // θ_K をこのサイクルのノックで決めた（確かめた）
                    st.k_age = 0;
                    st.k_verified = false;
                    (th, l)
                }
            });
            st.n_small = 0;
        } else {
            if st.k.is_some_and(|(k, _)| th <= k) {
                // 食い違い（ノックしたはずの時期でしない）：その端を捨て，進角の側へは刻みずつ戻る
                st.k = None;
                st.advancing = true;
            }
            st.s = Some(match st.s { Some((s, ls)) if s < th => (s, ls), _ => (th, l) });
            st.n_small = if o.ik_e < c.margin { st.n_small + 1 } else { 0 };
            // 収束の後に余裕が続いたら，進角の側へ区間を開く（S-12 の手順 5 の 5 の 2）
            if let (Some((k, _)), Some((s, _))) = (st.k, st.s) {
                if s - k <= c.dth && st.n_small >= c.n_margin {
                    st.k = None;
                    st.n_small = 0;
                    st.advancing = true;
                }
            }
        }
    }
    let cmd0 = if o.cmd.is_finite() { o.cmd } else { 0.0 };
    let mbt = st.mbt.unwrap_or(cmd0);
    // ノックの限界の候補
    let kl = match (st.k, st.s) {
        (None, None) => None,
        // ノックの区間を進角の側へ開いた後：ノックしなかった時期から進角の刻みずつ MBT へ．一度もノックしていなければ MBT（探索に入らない）
        (None, Some((s, _))) if st.advancing => Some(s - c.d_adv),
        (None, Some(_)) => None,
        // ノックしかしていない：遅角の側へ開く
        (Some((k, _)), None) => Some(k + c.d_ret),
        (Some((k, lk)), Some((s, ls))) => {
            if s - k <= c.dth {
                // 収束した：θ_K の記録が古ければ（n_margin サイクル以上前．初めの過渡や前の運転点のノックの名残り），θ_K の時期を 1 回試し直す．
                // ノックすれば確かめ済みにして θ_S へ戻る．しなければ θ_K を捨てて進角の側へ開く（上の食い違いの扱い）
                if !st.k_verified && st.k_age >= c.n_margin {
                    Some(k)
                } else {
                    st.k_verified = true;
                    Some(s)
                }
            } else {
                // ln I_K,e の割線（区間の端の 1 割より内側．出れば二分）
                let x = k + lk * (s - k) / (lk - ls);
                let (a, b) = (k + 0.1 * (s - k), s - 0.1 * (s - k));
                Some(if x.is_finite() { x.clamp(a, b) } else { 0.5 * (k + s) })
            }
        }
    };
    let cmd = match kl {
        None => mbt,
        Some(x) => mbt.max(x), // E-Q03：遅い方
    };
    if st.k.is_some() || cmd <= mbt {
        // ノックの区間ができたか，MBT に戻った
        st.advancing = false;
    }
    cmd.clamp(c.th_min, c.th_max)
}

/// E-Q01：自着火の遅れ [s]（Douaud と Eyzat．p は Pa，T_u は K）．
pub fn ignition_delay(c: &Combustion, p: f64, t_u: f64) -> f64 {
    c.c_ig * 17.68e-3 * (c.octane / 100.0).powf(3.402) * (p / 101_325.0).powf(-1.7) * (3800.0 / t_u).exp() // E-Q01
}

impl Default for Combustion {
    fn default() -> Self {
        Combustion { ignition: -20f64.to_radians(), a_w: 5.0, m_w: 2.0, c_b: 13.0, c_d: 3.5, b_m: 0.263, b_2: -0.847, phi_m: 1.13, t_ref: 298.0, p_ref: 101_325.0, seed: 1e-3, s_l_fixed: None, octane: 95.0, c_ig: 1.0, x_k: 1.0, control: None, forced: None }
    }
}

/// 筒内の壁の熱の設定（E-Y01〜E-Y04）．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CylinderWall {
    /// 倍率 $C_h$，壁温 $T_{w,c}$ [K]
    pub c_h: f64,
    pub t_w: f64,
}

impl Default for CylinderWall {
    fn default() -> Self {
        CylinderWall { c_h: 1.0, t_w: 450.0 }
    }
}

/// E-X07：層流燃焼速度 [m/s]（燃料か空気が無ければ 0）．
pub fn laminar_speed(c: &Combustion, phi: f64, t_u: f64, p: f64, xb_ivc: f64) -> f64 {
    stub!();
    if !(phi > 0.0 && phi.is_finite()) {
        return 0.0;
    }
    let s0 = (c.b_m + c.b_2 * (phi - c.phi_m).powi(2)).max(0.0);
    s0 * (t_u / c.t_ref).powf(2.18 - 0.8 * (phi - 1.0)) * (p / c.p_ref).powf(-0.16 + 0.22 * (phi - 1.0)) * (1.0 - 2.1 * xb_ivc).max(0.0) // E-X07
}

/// E-X04：燃えた割合（Wiebe 関数）．
pub fn wiebe_fraction(c: &Combustion, th: f64, th_s: f64, dtb: f64) -> f64 {
    if th <= th_s {
        return 0.0;
    }
    1.0 - (-c.a_w * ((th - th_s) / dtb).powf(c.m_w + 1.0)).exp() // E-X04
}

/// E-X06：燃える速さ [kg/s]（今の未燃部の質量に比例．逆に回る段では 0）．
pub fn burn_rate(c: &Combustion, m_u: f64, th: f64, th_s: f64, th_e: f64, dtb: f64, omega: f64) -> f64 {
    stub!();
    if !(th > th_s && th < th_e) {
        return 0.0;
    }
    m_u * c.a_w * (c.m_w + 1.0) / dtb * ((th - th_s) / dtb).powf(c.m_w) * omega.max(0.0) // E-X06
}

/// 掃気の設定（E-Z15〜E-Z17．S-08 の手順 11）：既燃ガスを多めに出す度合い $\beta$，吸気が混ざらずに抜ける割合 $\sigma$．既定はどちらも 0（すぐに完全に混ざる）．
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Scavenging {
    pub beta: f64,
    pub sigma: f64,
}

impl Scavenging {
    pub fn valid(&self) -> bool {
        self.beta >= 0.0 && self.beta.is_finite() && (0.0..=1.0).contains(&self.sigma)
    }
}

/// 掃気で決めた，排気弁の管端の容器の値．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ScavengeOut {
    /// 出る気体の組成 $Y_{ex}$，温度 $T_{ex}$（$h(T_{ex}, Y_{ex}) = h_{ex}$），比 enthalpy $h_{ex}$，抜ける割合 $w$
    pub y: [f64; NY],
    pub t: f64,
    pub h: f64,
    pub w: f64,
    /// 容器の気体定数と，凍結した比熱比
    pub r: f64,
    pub gamma: f64,
}

/// 吸気弁の側の値（掃気．E-Z16，E-Z17）：流量 $\dot m_{in}$ [kg/s]，管端のセルの組成，比 enthalpy．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ScavengeIn {
    pub mdot: f64,
    pub y: [f64; NY],
    pub h: f64,
}

/// E-Z15〜E-Z17：排気弁から出る気体の組成と比 enthalpy．`y`，`t`，`p`，`m` は筒内（1 ゾーン）の組成，温度，圧力，質量．`mdot_ex` は排気弁から出る流量（正），`dt` はステップの刻み．
#[allow(clippy::too_many_arguments)]
pub fn scavenge(rg: &RealGas, sc: &Scavenging, y: &[f64; NY], t: f64, p: f64, m: f64, mdot_ex: f64, dt: f64, inlet: Option<ScavengeIn>) -> Result<ScavengeOut, ThermoFail> {
    stub!();
    let mut warm = Warm::default();
    let at = |yy: &[f64; NY], tt: f64, warm: &mut Warm| -> Result<(f64, crate::thermo::Props), ThermoFail> {
        // 圧力 p，温度 tt の比 enthalpy（密度は状態方程式から．組成が密度による分を 1 回だけ入れ直す）
        let pr0 = rg.props(tt, p / (rg.r_air() * tt), yy, warm)?;
        let pr = rg.props(tt, p / (pr0.r * tt), yy, warm)?;
        Ok((pr.e + pr.r * tt, pr))
    };
    // E-Z15：既燃ガスを多めに出す（成分 0，1 が未燃，2〜5 が既燃の側．x_b = 0，1 ではそのまま）
    let mut yt = *y;
    let (xu, xb) = (y[0] + y[1], y[2] + y[3]);
    if sc.beta > 0.0 && xb > 0.0 && xu > 0.0 {
        let cap = if mdot_ex > 0.0 && dt > 0.0 { m / (mdot_ex * dt) } else { f64::INFINITY };
        let kappa = (1.0 + sc.beta).min(cap).max(1.0);
        let xbe = (kappa * xb).min(1.0);
        let (fu, fb) = ((1.0 - xbe) / xu, xbe / xb);
        yt = [y[0] * fu, y[1] * fu, y[2] * fb, y[3] * fb, y[4] * fb, y[5] * fb]; // E-Z15
    }
    let (ht, prt) = at(&yt, t, &mut warm)?;
    // E-Z16：吸気が混ざらずに抜ける分
    let mut w = 0.0;
    if let Some(i) = inlet {
        if sc.sigma > 0.0 && i.mdot > 0.0 && mdot_ex > 0.0 {
            w = (sc.sigma * i.mdot / mdot_ex).min(1.0);
            if dt > 0.0 {
                for k in 0..NY {
                    if i.y[k] > 0.0 {
                        w = w.min(m * y[k] / (mdot_ex * dt * i.y[k]));
                    }
                }
            }
            w = w.max(0.0);
        }
    }
    if w == 0.0 {
        return Ok(ScavengeOut { y: yt, t, h: ht, w, r: prt.r, gamma: (prt.cv + prt.r) / prt.cv });
    }
    let i = inlet.expect("抜ける割合が正なら吸気の側の値がある");
    let mut ye = [0.0; NY];
    for k in 0..NY {
        ye[k] = (1.0 - w) * yt[k] + w * i.y[k]; // E-Z16
    }
    let h = (1.0 - w) * ht + w * i.h; // E-Z17
    // 容器の温度：h(T_ex, Y_ex) = h_ex（Newton 法．傾きは凍結した定圧比熱）
    let mut te = t;
    for _ in 0..50 {
        let (hh, pr) = at(&ye, te, &mut warm)?;
        let d = (hh - h) / (pr.cv + pr.r);
        te -= d;
        if !(te.is_finite() && te > 0.0) {
            return Err(ThermoFail::OutOfRange);
        }
        if d.abs() <= 1e-10 * te {
            let (_, pr) = at(&ye, te, &mut warm)?;
            return Ok(ScavengeOut { y: ye, t: te, h, w, r: pr.r, gamma: (pr.cv + pr.r) / pr.cv });
        }
    }
    Err(ThermoFail::OutOfRange)
}

/// E-Y01〜E-Y04：Woschni の熱伝達率で求めた壁への熱（全体，未燃部，既燃部）[W]．
/// `v_u` は未燃部の体積（1 ゾーンなら `v`）．`motored` は $p_r (V_r/V)^{1.33}$，`closed` は弁がどちらも閉じているか．
#[allow(clippy::too_many_arguments)]
pub fn wall_heat(w: &CylinderWall, g: &Geometry, v: f64, p: f64, omega: f64, m_u: f64, t_u: f64, m_b: f64, t_b: f64, v_u: f64, refs: (f64, f64, f64), closed: bool) -> (f64, f64, f64) {
    stub!();
    let (p_r, v_r, t_r) = refs;
    let (c1, c2) = if closed { (2.28, 3.24e-3) } else { (6.18, 0.0) };
    let motored = p_r * (v_r / v).powf(1.33);
    let wv = c1 * g.stroke * omega.abs() / std::f64::consts::PI + c2 * g.vd() * t_r / (p_r * v_r) * (p - motored).max(0.0);
    let m = m_u + m_b;
    let tbar = (m_u * t_u + m_b * t_b) / m;
    let h = w.c_h * 3.26 * g.bore.powf(-0.2) * (p / 1000.0).powf(0.8) * tbar.powf(-0.55) * wv.powf(0.8); // E-Y01
    let area = 0.5 * std::f64::consts::PI * g.bore * g.bore + 4.0 * v / g.bore;
    if m_b <= 0.0 {
        // 1 ゾーン：全部が未燃部の側（V_u = V）
        let q = h * area * (t_u - w.t_w); // E-Y02（1 ゾーン）
        return (q, q, 0.0);
    }
    // 2 ゾーン：それぞれの温度差と，体積の割合で分けた面積（V_u + V_b = V）
    let fu = v_u / v;
    let qu = h * area * fu * (t_u - w.t_w); // E-Y03
    let qb = h * area * (1.0 - fu) * (t_b - w.t_w); // E-Y04
    (qu + qb, qu, qb) // E-Y02
}

/// 燃焼の状態（サイクルごと）．
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct BurnState {
    /// 0 点火の前，1 点火した（燃焼の始まりの前），2 燃えている，3 終わった（失火を含む）
    pub phase: u8,
    /// 次の点火の気筒のクランク角（絶対の値）
    pub ign_next: f64,
    pub theta_s: f64,
    pub theta_e: f64,
    pub dtb: f64,
    pub s_l: f64,
    pub misfire: bool,
    pub eta_b: f64,
    /// 燃焼の始まりの 2 ゾーンの圧力の反復の回数，混ぜたときの保存の残差（質量，内部エネルギー）
    pub start_iters: u32,
    pub merge_residual: (f64, f64),
    /// 未燃部が 1200 K を超えた（S-09 の手順 9）
    pub hot_unburned: bool,
    /// 2 ゾーンの間の，RK のすべての段の状態での既燃部の温度の最大（S-09 のテスト 8．種の直後の跳ねを見る）
    pub t_b_max: f64,
    /// 着火遅れが燃焼の終わり（排気弁の開き）を越えて燃えなかった（S-10 の手順 3．失火とは別）
    pub late: bool,
    /// 点火の基準（次の点火のサイクルの圧縮上死点の絶対の角度）と，今の点火時期の指令（S-12 の手順 6）
    pub ign_base: f64,
    pub ign_cmd: f64,
    /// ノックの指標を積分しているか，止める角度（絶対の値．無ければ NaN），点火時期の制御の状態（S-12）
    pub ik_active: bool,
    pub ik_stop: f64,
    pub ign: IgnState,
}

/// 既燃部の初めの状態（テストで初めから 2 ゾーンを置くとき）．
#[derive(Clone, Copy, Debug)]
pub struct BurnedInit {
    /// 既燃部の質量の割合，温度，組成
    pub fraction: f64,
    pub t: f64,
    pub y: [f64; NY],
}

/// 気筒の初めの状態（未燃部．圧力は 2 つのゾーンで共通）．
#[derive(Clone, Copy, Debug)]
pub struct CylinderInit {
    pub p: f64,
    pub t: f64,
    pub y: [f64; NY],
    pub burned: Option<BurnedInit>,
}

/// 状態量の並び：0 未燃部の質量，1 既燃部の質量，2 全内部エネルギー，3 未燃部のエントロピー，4.. 未燃部の成分の質量，4 + NY.. 既燃部の成分の質量，4 + 2NY 液体の燃料の質量．
pub(crate) const NQC: usize = 6 + 2 * NY;
pub(crate) const MU: usize = 0;
pub(crate) const MB: usize = 1;
pub(crate) const UU: usize = 2;
pub(crate) const SU: usize = 3;
pub(crate) const YU: usize = 4;
pub(crate) const YB: usize = 4 + NY;
/// 筒内の液体の燃料の質量（S-11 の手順 3．E-I01）
pub(crate) const FL: usize = 4 + 2 * NY;
/// ノックの指標 $I_K$（S-12 の手順 1．E-Q02）
pub(crate) const IK: usize = 5 + 2 * NY;

/// 気筒の原始の量（その段の値）．
#[derive(Clone, Copy, Debug, Default)]
pub struct CylinderState {
    /// 圧力，体積，体積の時間微分
    pub p: f64,
    pub v: f64,
    pub dvdt: f64,
    /// 2 ゾーンか
    pub two: bool,
    /// 未燃部（1 ゾーンなら筒内）の温度，密度，体積，比内部エネルギー，組成
    pub t_u: f64,
    pub rho_u: f64,
    pub v_u: f64,
    pub e_u: f64,
    pub y_u: [f64; NY],
    /// 既燃部の温度と体積（1 ゾーンなら 0）
    pub t_b: f64,
    pub v_b: f64,
    /// 弁から見た容器の値：比全 enthalpy（流速を持たないので比 enthalpy），凍結した比熱比と気体定数
    pub h: f64,
    pub gamma: f64,
    pub r: f64,
    /// 2 ゾーンの圧力を求めた反復の回数
    pub iters: u32,
}

/// 1 サイクルの記録（S-08 の手順 8）．
#[derive(Clone, Copy, Debug, Default)]
pub struct CycleRecord {
    pub cycle: u64,
    /// 内部エネルギーの増分，仕事 $\int p\,dV$，弁を通って入った全 enthalpy，壁への熱（S-08 では 0）
    pub du: f64,
    pub work: f64,
    pub h_valves: f64,
    pub q_wall: f64,
    /// 第一法則の残差 $\Delta U - (-W + H + Q)$
    pub residual: f64,
    /// 吸気弁が閉じた時点の筒内の質量と，既燃ガスの割合（E-Z13）
    pub m_ivc: f64,
    pub xb_ivc: f64,
    /// 吸気弁から入った質量（正味）
    pub m_intake: f64,
    /// 燃焼（S-09）：燃える割合 η_b（E-X03），燃焼の始まりと終わりの気筒のクランク角，点火の時点の層流燃焼速度，失火か，最高圧力
    pub eta_b: f64,
    pub theta_s: f64,
    pub theta_e: f64,
    pub s_l: f64,
    pub misfire: bool,
    pub p_max: f64,
    /// 図示平均有効圧 $W/V_d$ [Pa]（S-10 の手順 1），着火遅れが燃焼の終わりを越えて燃えなかったか
    pub imep: f64,
    pub late: bool,
    /// 直噴（S-11 の手順 5）：噴いた質量，噴射の始まりと終わりの気筒のクランク角（無ければ NaN）
    pub m_inj: f64,
    pub theta_inj_s: f64,
    pub theta_inj_e: f64,
    /// 排気弁を出た未燃の空気 $m_{sc}$（E-I04），吸気弁から入った未燃の空気，吸気弁が閉じた時点の筒内の未燃の空気，TR（E-I05．入った空気が無ければ NaN）
    pub m_sc: f64,
    pub m_a_in: f64,
    pub m_a_ivc: f64,
    pub tr: f64,
    /// 排気弁を出た気体の全体の当量比，点火の時点の当量比，筒内から吸気側へ戻った質量
    pub phi_ex: f64,
    pub phi_c: f64,
    pub backflow_in: f64,
    /// サイクルの終わり（吸気弁が閉じた時点）の筒内の温度 [K]
    pub t_ivc: f64,
    /// ノック（S-12 の手順 3）：点火時期（上死点からの角度），区切りの角度 θ_K での指標 I_K,e（E-Q02．x_K = 1 なら燃焼の終わり），ノックか，I_K が 1 に達した気筒のクランク角（無ければ NaN），
    /// 燃えた割合 50 % の角度（上死点から．届かなければ None），最も遅い点火時期でもノックした（限界で消えない）
    pub theta_ign: f64,
    pub ik_e: f64,
    pub knock: bool,
    pub ik_onset: f64,
    pub theta_50: Option<f64>,
    pub knock_stuck: bool,
    /// 体積効率（E-A08．S-13 の手順 3）：基準が大気の密度，サージタンクのサイクルの平均の密度（基準が無ければ NaN）
    pub eta_v_atm: f64,
    pub eta_v_tank: f64,
    /// 回転（S-14 の手順 9．系の全体の値をこの気筒の記録の区間で）：平均の回転数 [rpm]，∮T_g dθ，摩擦の仕事，動力計の仕事 [J]
    pub rpm_mean: f64,
    pub w_gas_torque: f64,
    pub w_friction: f64,
    pub w_dyno: f64,
    /// 軸の仕事（E-A17．S-15 の手順 5）[J]
    pub w_brake: f64,
}

/// サイクルの系列の分類（S-10 の手順 2．K-79）．
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CycleClass {
    /// 周期定常
    Steady,
    /// 周期 2
    Period2,
    /// それ以外
    Other,
}

/// 系列の分類（S-10 の手順 2）：連続する 2 つの差の最大が `eps` × 平均の絶対値以下なら周期定常，そうでなく 2 つおきの差の最大がそれ以下なら周期 2，それ以外．
/// 系列は 4 つ以上（足りなければ `None`）．
pub fn classify(x: &[f64], eps: f64) -> Option<CycleClass> {
    if x.len() < 4 {
        return None;
    }
    let mean = x.iter().sum::<f64>() / x.len() as f64;
    let lim = eps * mean.abs();
    let d = |k: usize| x.windows(k + 1).map(|w| (w[k] - w[0]).abs()).fold(0.0_f64, f64::max);
    Some(if d(1) <= lim {
        CycleClass::Steady
    } else if d(2) <= lim {
        CycleClass::Period2
    } else {
        CycleClass::Other
    })
}

/// 気筒ごとに持つサイクルの記録の数（S-10 の手順 1）．
pub const N_REC: usize = 64;

/// 積算（段の重みで）．
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Acc {
    pub work: f64,
    pub hv: f64,
    pub m_intake: f64,
    pub u_start: f64,
    pub cycle: i64,
    pub m_ivc: f64,
    pub xb_ivc: f64,
    pub q_wall: f64,
    pub p_max: f64,
    pub eta_b: f64,
    pub s_l: f64,
    pub misfire: bool,
    pub theta_s: f64,
    pub theta_e: f64,
    pub late: bool,
    pub m_inj: f64,
    pub inj_s: f64,
    pub inj_e: f64,
    pub m_sc: f64,
    pub m_a_in: f64,
    pub ex_fuel: f64,
    pub ex_air: f64,
    pub phi_c: f64,
    pub back_in: f64,
    pub theta_ign: f64,
    pub ik_e: f64,
    pub ik_onset: f64,
    pub theta_50: Option<f64>,
    /// サージタンクの密度の時間の積分と時間（体積効率の基準．S-13）
    pub rho_tank_t: f64,
    pub t_rec: f64,
    /// 記録の初めの回転の積算と時刻
    pub rot_start: [f64; 5],
    pub t_start: f64,
}

impl Acc {
    /// 新しいサイクルの初めの値（噴射の角度，点火時期，指標は無し）．
    pub(crate) fn start(u: f64, cycle: i64, m_ivc: f64, xb_ivc: f64) -> Self {
        Acc { u_start: u, cycle, m_ivc, xb_ivc, inj_s: f64::NAN, inj_e: f64::NAN, theta_ign: f64::NAN, ik_e: f64::NAN, ik_onset: f64::NAN, ..Default::default() }
    }
}

#[derive(Clone)]
pub struct Cylinder {
    pub cfg: CylinderConfig,
    pub(crate) q: [f64; NQC],
    pub(crate) q0: [f64; NQC],
    pub(crate) k: [f64; NQC],
    pub(crate) st: CylinderState,
    pub(crate) acc: Acc,
    pub(crate) acc0: Acc,
    pub(crate) last: Option<CycleRecord>,
    pub(crate) last0: Option<CycleRecord>,
    /// 最近の N_REC サイクルの記録（古い順．S-10 の手順 1）
    pub(crate) series: std::collections::VecDeque<CycleRecord>,
    /// 仕事 $\int p\,dV$ と壁への熱の積算（作ってから．段の重みで），ステップの初めの値
    pub(crate) work_sum: f64,
    pub(crate) work_sum0: f64,
    pub(crate) heat_sum: f64,
    pub(crate) heat_sum0: f64,
    /// 燃焼の状態とステップの初めの値，Woschni の基準（吸気弁が閉じた時点の p，V，T）
    pub(crate) burn: BurnState,
    pub(crate) burn0: BurnState,
    pub(crate) wref: (f64, f64, f64),
    /// 燃焼で移る CO と NO の変化（$\hat Y$ の分）の，このステップの積算 [kg]
    pub(crate) made: [f64; 2],
    warm_eq: Warm,
    /// ステップの初めの状態量（途中で止めたときに戻す．段の中で 1 ゾーンに混ぜると q0 も変わるので別に持つ）
    pub(crate) saved: [f64; NQC],
    pub(crate) saved_st: CylinderState,
    warm_u: Warm,
    warm_b: Warm,
    /// 直噴（S-11）：噴射の期間の中か（ステップの初めの角度で決める）とステップの初めの値，液体の比 enthalpy $h_{f,l}$，作ってから噴いた質量とステップの初めの値
    pub(crate) inj_on: bool,
    pub(crate) inj_on0: bool,
    h_fl: f64,
    pub(crate) inj_sum: f64,
    pub(crate) inj_sum0: f64,
    /// 噴射量の指令 [kg]（S-15 の手順 3），最も新しい吸気弁の閉じの筒内の未燃の空気 [kg]（初めは筒内の初めの状態の値），量論空燃比
    pub(crate) m_cmd: f64,
    pub(crate) m_a_last: f64,
    afst: f64,
    /// 系が与える目標の当量比 φ_t（排気の温度の制限．S-16 の手順 4）．あれば設定の値の代わりに使う
    pub(crate) phi_override: Option<f64>,
    /// 噴射量の倍率 $g_n(1 + c_{com} + c_n)$（E-N04．S-19．制御が無ければ 1）と，最後の噴射の指令 $m_{ref}$
    pub(crate) fuel_mult: f64,
    m_ref: f64,
}

/// 比熱が一定の気体の比エントロピー（定数を除く）．
fn s_ideal(g: &Gas, t: f64, rho: f64) -> f64 {
    g.cv() * t.ln() - g.r * rho.ln()
}

impl Cylinder {
    /// 気筒のクランク角 $\theta_n$ での初めの状態から作る．
    pub fn new(cfg: CylinderConfig, init: &CylinderInit, th_n: f64, gas: &Gas, real: &Option<RealGas>) -> Result<Self, ThermoFail> {
        stub!();
        let v = cfg.geom.volume(th_n);
        let mut c = Cylinder { cfg, q: [0.0; NQC], q0: [0.0; NQC], k: [0.0; NQC], st: CylinderState::default(), acc: Acc::default(), acc0: Acc::default(), last: None, last0: None, series: std::collections::VecDeque::with_capacity(N_REC), work_sum: 0.0, work_sum0: 0.0, heat_sum: 0.0, heat_sum0: 0.0, burn: BurnState::default(), burn0: BurnState::default(), wref: (0.0, 0.0, 0.0), made: [0.0; 2], warm_eq: Warm::default(), saved: [0.0; NQC], saved_st: CylinderState::default(), warm_u: Warm::default(), warm_b: Warm::default(), inj_on: false, inj_on0: false, h_fl: 0.0, inj_sum: 0.0, inj_sum0: 0.0, m_cmd: 0.0, m_a_last: 0.0, afst: f64::NAN, phi_override: None, fuel_mult: 1.0, m_ref: 0.0 };
        // 圧力と温度からの密度，比内部エネルギー，比エントロピー
        let state = |t: f64, y: &[f64; NY], w: &mut Warm| -> Result<(f64, f64, f64), ThermoFail> {
            match real {
                None => {
                    let rho = init.p / (gas.r * t);
                    Ok((rho, gas.cv() * t, s_ideal(gas, t, rho)))
                }
                Some(rg) => {
                    let mut rho = init.p / (rg.r_air() * t);
                    for _ in 0..50 {
                        rho = init.p / (rg.props(t, rho, y, w)?.r * t);
                    }
                    let pr = rg.props(t, rho, y, w)?;
                    Ok((rho, pr.e, rg.entropy(t, rho, y, w)?))
                }
            }
        };
        let (rho_u, e_u, s_u) = state(init.t, &init.y, &mut c.warm_u)?;
        match init.burned {
            None => {
                let m = rho_u * v;
                c.q[MU] = m;
                c.q[UU] = m * e_u;
                for k in 0..NY {
                    c.q[YU + k] = m * init.y[k];
                }
            }
            Some(b) => {
                let (rho_b, e_b, _) = state(b.t, &b.y, &mut c.warm_b)?;
                let m = v / ((1.0 - b.fraction) / rho_u + b.fraction / rho_b);
                let (mu, mb) = ((1.0 - b.fraction) * m, b.fraction * m);
                c.q[MU] = mu;
                c.q[MB] = mb;
                c.q[UU] = mu * e_u + mb * e_b;
                c.q[SU] = mu * s_u;
                for k in 0..NY {
                    c.q[YU + k] = mu * init.y[k];
                    c.q[YB + k] = mb * b.y[k];
                }
                c.st.two = true;
            }
        }
        c.st.t_u = init.t;
        c.st.p = init.p;
        c.st.t_b = init.burned.map(|b| b.t).unwrap_or(0.0);
        c.wref = (init.p, v, init.t);
        c.acc = Acc::start(c.q[UU], 0, 0.0, 0.0);
        if let (Some(inj), Some(rg)) = (c.cfg.injection, real.as_ref()) {
            c.h_fl = rg.fuel_enthalpy(inj.t_l) - inj.h_fg; // S-11 の手順 1 の 7
            c.afst = rg.af_st();
            c.m_cmd = inj.m_inj;
        }
        // 最初の吸気弁の閉じより前の噴射は，筒内の初めの状態の空気から（S-15 の手順 3．0 サイクル目も有限）
        c.m_a_last = c.q[YU];
        if let Some(cb) = c.cfg.combustion {
            // 次の点火：圧縮上死点（θ_n = 4πk）からの角度
            let k = ((th_n - cb.ignition) / CYCLE).floor() + 1.0;
            c.burn.ign_base = k * CYCLE;
            c.burn.ign_cmd = cb.ignition;
            c.burn.ign_next = k * CYCLE + cb.ignition;
            // 指標は始めから積分する（弁が閉じた状態で始めた気筒．最初の吸気弁の閉じで 0 に戻す）
            c.burn.ik_active = true;
            c.burn.ik_stop = f64::NAN;
        }
        Ok(c)
    }

    /// 2 ゾーンなら 1 ゾーンに混ぜる（質量，内部エネルギー，成分を保存．状態量の線形の和なので，段の初めの値 q0 にも同じことをする）．
    pub(crate) fn merge(&mut self) {
        if !self.st.two {
            return;
        }
        for q in [&mut self.q, &mut self.q0, &mut self.k] {
            q[MU] += q[MB];
            q[MB] = 0.0;
            q[SU] = 0.0;
            for k in 0..NY {
                q[YU + k] += q[YB + k];
                q[YB + k] = 0.0;
            }
        }
        self.st.two = false;
    }

    /// その段の原始の量（E-Z07〜E-Z10，E-Z12）．`th_n` は気筒のクランク角，`omega` は角速度．
    pub(crate) fn state(&mut self, th_n: f64, omega: f64, gas: &Gas, real: &Option<RealGas>) -> Result<(), ThermoFail> {
        let g = &self.cfg.geom;
        let (v, dvdt) = (g.volume(th_n), g.dvdth(th_n) * omega);
        // 片方のゾーンがごく小さければ 1 ゾーンに混ぜる（S-08 の手順 5 の 8）
        if self.st.two {
            let m = self.q[MU] + self.q[MB];
            if self.q[MU] < 1e-12 * m || self.q[MB] < 1e-12 * m {
                self.merge();
            }
        }
        let mut st = CylinderState { v, dvdt, two: self.st.two, ..self.st };
        if !st.two {
            let m = self.q[MU];
            if !(m > 0.0 && m.is_finite()) {
                return Err(ThermoFail::OutOfRange);
            }
            let rho = m / v;
            let e = self.q[UU] / m;
            let y: [f64; NY] = std::array::from_fn(|k| self.q[YU + k] / m);
            let (t, r, gamma) = match real {
                None => (gas.temperature(e), gas.r, gas.gamma),
                Some(rg) => {
                    let (t, pr) = rg.temperature(rho, e, &y, self.st.t_u, &mut self.warm_u)?; // E-Z10
                    (t, pr.r, (pr.cv + pr.r) / pr.cv)
                }
            };
            let p = rho * r * t; // E-Z08
            if !(p > 0.0 && p.is_finite()) {
                return Err(ThermoFail::OutOfRange);
            }
            st.p = p;
            st.t_u = t;
            st.rho_u = rho;
            st.v_u = v;
            st.e_u = e;
            st.y_u = y;
            st.t_b = 0.0;
            st.v_b = 0.0;
            st.h = e + p / rho; // E-Z12
            st.gamma = gamma;
            st.r = r;
            st.iters = 0;
        } else {
            self.two_zone(&mut st, gas, real)?;
        }
        self.st = st;
        Ok(())
    }

    /// 2 ゾーン：既燃部の体積の割合の対数 $z = \ln(V_b/V)$ についての 1 変数の方程式 $F(z) = p_b - p_u = 0$ を挟み込みの割線法で解く．
    /// $V_b$ を決めると $V_u = V - V_b$，未燃部は $S_u$ と $\rho_u$ から温度（密度一定の Newton 法），$U_b = U - U_u$ から既燃部の温度が決まる．
    /// $F$ は $z$ について減る（既燃部が小さい燃焼の始まりでも，圧力を未知数にしたときのように急にならない）．
    fn two_zone(&mut self, st: &mut CylinderState, gas: &Gas, real: &Option<RealGas>) -> Result<(), ThermoFail> {
        let (mu, mb, u, su) = (self.q[MU], self.q[MB], self.q[UU], self.q[SU]);
        let yu: [f64; NY] = std::array::from_fn(|k| self.q[YU + k] / mu);
        let yb: [f64; NY] = std::array::from_fn(|k| self.q[YB + k] / mb);
        let s_target = su / mu;
        let v = st.v;
        let (mut wu, mut wb) = (self.warm_u, self.warm_b);
        let (tu0, tb0) = (self.st.t_u, self.st.t_b);
        // ある z での (F, [T_u, ρ_u, e_u, T_b, ρ_b, p_u])．未燃部の温度が求まらないか，既燃部の温度が下の端を下回れば F = −∞（z を下げる）
        let mut eval = |z: f64| -> (f64, [f64; 6]) {
            let vb = v * z.exp();
            let vu = v - vb;
            if vu <= 0.0 {
                return (f64::NEG_INFINITY, [0.0; 6]);
            }
            let rhou = mu / vu;
            // 未燃部：s_u(T_u, ρ_u) = S_u/m_u（密度一定．ds/dT = c_v/T）
            let zu = match real {
                None => {
                    let t = ((s_target + gas.r * rhou.ln()) / gas.cv()).exp();
                    Some((t, gas.cv() * t, gas.r))
                }
                Some(rg) => {
                    let mut t = tu0.max(250.0);
                    let mut out = None;
                    let mut last = (f64::INFINITY, 0.0, 0.0, 0.0);
                    for _ in 0..60 {
                        let (Ok(pr), Ok(sv)) = (rg.props(t, rhou, &yu, &mut wu), rg.entropy(t, rhou, &yu, &mut wu)) else { break }; // E-R07（未燃部は拘束した平衡）
                        let dt = (sv - s_target) / (pr.cv / t);
                        let tn = (t - dt).clamp(200.0, 4000.0);
                        // 止める条件：一歩が温度の 1e-12（比エントロピーの値の丸めの雑音で，それより小さくはならない）
                        if (tn - t).abs() <= 1e-12 * t {
                            out = Some((t, pr.e, pr.r));
                            break;
                        }
                        last = ((tn - t).abs() / t, t, pr.e, pr.r);
                        t = tn;
                    }
                    if out.is_none() && last.0 <= 1e-9 {
                        out = Some((last.1, last.2, last.3));
                    }
                    out
                }
            };
            let Some((tu, eu, ru)) = zu else { return (f64::NEG_INFINITY, [0.0; 6]) };
            let pu = rhou * ru * tu;
            let rhob = mb / vb;
            let eb = (u - mu * eu) / mb;
            let (tb, rb) = match real {
                None => (gas.temperature(eb), gas.r),
                Some(rg) => match rg.temperature(rhob, eb, &yb, tb0, &mut wb) {
                    // E-R08（既燃部は拘束した平衡．CO と NO は運ぶ値）
                    Ok((t, pr)) => (t, pr.r),
                    Err(_) => return (f64::NEG_INFINITY, [0.0; 6]),
                },
            };
            if tb.is_nan() || tb <= 0.0 {
                return (f64::NEG_INFINITY, [0.0; 6]);
            }
            (rhob * rb * tb - pu, [tu, rhou, eu, tb, rhob, pu])
        };
        // 区間を作る（前の段の V_b/V から．無ければ質量の割合から）
        let z0 = if self.st.v_b > 0.0 && self.st.v_b < v { (self.st.v_b / v).ln() } else { (mb / (mu + mb)).ln() };
        let (mut lo, mut hi) = (z0, z0);
        let (mut flo, mut xlo) = eval(lo);
        let (mut fhi, mut xhi) = (flo, xlo);
        let mut n = 0;
        // F(lo) > 0（V_b が小さすぎる側），F(hi) < 0
        while flo <= 0.0 {
            lo -= 1.0;
            (flo, xlo) = eval(lo);
            n += 1;
            if n > 80 {
                return Err(ThermoFail::OutOfRange);
            }
        }
        while fhi >= 0.0 {
            hi = (hi + 0.5).min(-1e-12);
            (fhi, xhi) = eval(hi);
            n += 1;
            if n > 160 {
                return Err(ThermoFail::OutOfRange);
            }
        }
        let (mut fl, mut fh) = (flo, fhi);
        let mut side = 0;
        let mut it = 0u32;
        let tol = 1e-13_f64.max(1e-15 * (mu + mb) / mb);
        let (_, x) = loop {
            it += 1;
            // 止める条件：圧力の差が圧力の tol 以下（既燃部が小さいときは V_b = V − V_u の桁落ちの分だけ緩める．S-09 の手順 2 の 3），または z の区間が 1e-13
            if flo.is_finite() && flo.abs() <= tol * xlo[5] {
                break (lo, xlo);
            }
            if fhi.is_finite() && fhi.abs() <= tol * xhi[5] {
                break (hi, xhi);
            }
            if hi - lo <= 1e-13 {
                if !flo.is_finite() && !fhi.is_finite() {
                    return Err(ThermoFail::OutOfRange);
                }
                break if flo.is_finite() && (!fhi.is_finite() || flo.abs() < fhi.abs()) { (lo, xlo) } else { (hi, xhi) };
            }
            if it > 200 {
                return Err(ThermoFail::OutOfRange);
            }
            let mut z = if fl.is_finite() && fh.is_finite() { (lo * fh - hi * fl) / (fh - fl) } else { 0.5 * (lo + hi) };
            if !(z > lo && z < hi) {
                z = 0.5 * (lo + hi);
            }
            let (f, xx) = eval(z);
            if f > 0.0 {
                (lo, flo, xlo, fl) = (z, f, xx, f);
                if side == 1 {
                    fh *= 0.5;
                }
                side = 1;
            } else {
                (hi, fhi, xhi, fh) = (z, f, xx, f);
                if side == -1 {
                    fl *= 0.5;
                }
                side = -1;
            }
        };
        let [tu, rhou, eu, tb, rhob, pu] = x;
        self.warm_u = wu;
        self.warm_b = wb;
        st.p = pu; // E-Z07（2 つのゾーンの圧力の差は止める条件の大きさ）
        st.t_u = tu;
        st.rho_u = rhou;
        st.v_u = mu / rhou; // E-Z08
        st.e_u = eu;
        st.y_u = yu;
        st.t_b = tb;
        st.v_b = mb / rhob; // E-Z09
        st.h = eu + pu / rhou; // E-Z12
        let (gamma, r) = match real {
            None => (gas.gamma, gas.r),
            Some(rg) => {
                let pr = rg.props(tu, rhou, &yu, &mut self.warm_u)?;
                ((pr.cv + pr.r) / pr.cv, pr.r)
            }
        };
        st.gamma = gamma;
        st.r = r;
        st.iters = it;
        Ok(())
    }

    /// 燃焼の出来事（S-09 の手順 1，2，4）：ステップの初めの気筒のクランク角 `th` で，点火，燃焼の始まり（種），燃焼の終わり（混ぜる）．
    pub(crate) fn events(&mut self, th: f64, omega: f64, real: &Option<RealGas>) -> Result<(), ThermoFail> {
        let Some(cb) = self.cfg.combustion else { return Ok(()) };
        let Some(rg) = real.as_ref() else { return Err(ThermoFail::OutOfRange) };
        // 燃焼の終わり（燃えている間に θ_e を越えたか，弁が開いて混ぜてあった）
        if self.burn.phase == 2 && (th >= self.burn.theta_e || !self.st.two) {
            let before = self.totals();
            self.merge();
            let after = self.totals();
            self.burn.merge_residual = (after.0 - before.0, after.1 - before.1);
            self.burn.eta_b = wiebe_fraction(&cb, th.min(self.burn.theta_e), self.burn.theta_s, self.burn.dtb); // E-X03
            self.burn.phase = 3;
            self.acc.eta_b = self.burn.eta_b;
        }
        // ノックの指標（S-12 の手順 1，3）：1 に達した角度と，燃焼の終わり（失火は排気弁の開き）で止める
        if self.burn.ik_active {
            if self.q[IK] >= 1.0 && self.acc.ik_onset.is_nan() {
                self.acc.ik_onset = th;
            }
            if th >= self.burn.ik_stop {
                self.acc.ik_e = self.q[IK];
                self.burn.ik_active = false;
                self.burn.ik_stop = f64::NAN;
            }
        }
        // 上死点での瞬間の燃焼（S-30 の手順 3 の 4．計算し直しの場合 4）：点火と Wiebe の燃焼の代わりに，上死点で 1 回だけ行う
        if let Some(ForcedBurn::Tdc { eta_b }) = cb.forced {
            if self.burn.phase != 1 && self.burn.phase != 2 && th >= self.burn.ign_base {
                let base = self.burn.ign_base;
                self.burn.ign_base += CYCLE;
                self.burn.ign_next = self.burn.ign_base + self.burn.ign_cmd;
                self.burn.theta_s = base;
                self.burn.dtb = 0.0;
                self.burn.theta_e = base;
                self.burn.ik_stop = f64::NAN;
                self.burn.late = false;
                let burn = eta_b > 0.0 && !self.st.two;
                self.burn.misfire = !burn;
                self.acc.misfire = !burn;
                self.acc.late = false;
                self.acc.theta_s = base;
                self.acc.theta_e = base;
                if burn {
                    // 燃焼の始まりの「種」と同じ操作（U と V を変えない．未燃部はエントロピーを保つ）を，割合 η_b で
                    let st = self.st;
                    let m = self.q[MU];
                    let sv = rg.entropy(st.t_u, st.rho_u, &st.y_u, &mut self.warm_u)?;
                    let yhat = hat_y(rg, &st.y_u, st.y_u[4]);
                    let eps = eta_b.min(1.0 - 1e-9);
                    for k in 0..NY {
                        self.q[YU + k] *= 1.0 - eps;
                        self.q[YB + k] = eps * m * yhat[k]; // E-Z06
                    }
                    self.made[0] += eps * m * (yhat[4] - st.y_u[4]);
                    self.q[MU] = (1.0 - eps) * m;
                    self.q[MB] = eps * m;
                    self.q[SU] = (1.0 - eps) * m * sv;
                    self.st.two = true;
                    self.st.t_b = 0.0;
                    self.state(th, omega, &crate::gas::Gas::air(), real)?;
                    self.burn.start_iters = self.st.iters;
                    // すぐに 1 ゾーンに混ぜる（S-09 の燃焼の終わりと同じ）
                    let before = self.totals();
                    self.merge();
                    let after = self.totals();
                    self.burn.merge_residual = (after.0 - before.0, after.1 - before.1);
                    self.state(th, omega, &crate::gas::Gas::air(), real)?;
                }
                self.burn.phase = 3;
                self.burn.eta_b = if burn { eta_b } else { 0.0 };
                self.acc.eta_b = self.burn.eta_b;
            }
            return Ok(());
        }
        // 点火
        if self.burn.phase != 1 && self.burn.phase != 2 && th >= self.burn.ign_next {
            let ign = self.burn.ign_next;
            let base = self.burn.ign_base;
            self.acc.theta_ign = ign - base;
            self.burn.ign_base += CYCLE;
            self.burn.ign_next = self.burn.ign_base + self.burn.ign_cmd;
            let evo = ign + (self.cfg.exhaust.theta_o - ign).rem_euclid(CYCLE);
            // 失火と遅れて燃えないサイクルは，排気弁の開きで指標を止める（下で燃えるなら燃焼の終わりにする）
            self.burn.ik_stop = evo;
            let st = self.st;
            let y = st.y_u;
            let phi = if y[0] > 0.0 { rg.af_st() * y[1] / y[0] } else { 0.0 };
            let s_l = match cb.s_l_fixed {
                // S-10 の手順 4：燃料か空気が無ければ失火のまま
                Some(v) if y[0] > 0.0 && y[1] > 0.0 => v.max(0.0),
                Some(_) => 0.0,
                None => laminar_speed(&cb, phi, st.t_u, st.p, self.acc.xb_ivc),
            };
            self.burn.s_l = s_l;
            self.acc.s_l = s_l;
            self.acc.phi_c = phi;
            // 燃焼の始まりと期間を与えた形（S-30 の場合 3）では，失火の判定をしない（実際の解で燃えたサイクルだけに使う）
            let forced = match cb.forced {
                Some(ForcedBurn::Wiebe { theta_s, dtb }) => Some((theta_s, dtb)),
                _ => None,
            };
            if (forced.is_none() && s_l <= 0.0) || omega <= 0.0 || self.st.two {
                // 失火：G，着火遅れ，期間を計算しない（S-09 の手順 1）
                self.burn.phase = 3;
                self.burn.misfire = true;
                self.burn.late = false;
                self.burn.eta_b = 0.0;
                self.acc.misfire = true;
                self.acc.late = false;
                self.acc.eta_b = 0.0;
            } else {
                let g = &self.cfg.geom;
                let cm = g.stroke * omega / std::f64::consts::PI;
                let nu = rg.viscosity(st.t_u) / st.rho_u; // E-F06
                let gg = cm * nu / (g.bore * s_l * s_l); // E-X08
                let dtd = cb.c_d * gg.cbrt(); // E-X09
                let dtb = cb.c_b * gg.cbrt(); // E-X02
                let theta_s = ign + dtd; // E-X01
                let (theta_s, dtb) = match forced {
                    Some((ts, d)) => (base + ts, d),
                    None => (theta_s, dtb),
                };
                // 排気弁の開きの角度（位相は点火の時点で一定とみなす）は上で求めた evo
                self.burn.theta_s = theta_s;
                self.burn.dtb = dtb;
                self.burn.theta_e = (theta_s + dtb).min(evo); // E-X03
                self.burn.phase = 1;
                self.burn.misfire = false;
                self.burn.late = false;
                self.acc.misfire = false;
                self.acc.late = false;
                if theta_s < self.burn.theta_e {
                    // ノックの指標の区切りの角度 θ_K（E-Q02）：燃えた割合が x_K に達する角度．燃焼の終わりを超えない（x_K = 1 なら燃焼の終わり）
                    self.burn.ik_stop = if cb.x_k < 1.0 { (theta_s + dtb * (-(1.0 - cb.x_k).ln() / cb.a_w).powf(1.0 / (cb.m_w + 1.0))).min(self.burn.theta_e) } else { self.burn.theta_e };
                    // 燃えた割合 50 % の角度（E-X04 の逆．燃焼の終わりまでに届かなければ無し）
                    let t50 = theta_s + dtb * (std::f64::consts::LN_2 / cb.a_w).powf(1.0 / (cb.m_w + 1.0));
                    self.acc.theta_50 = (t50 <= self.burn.theta_e).then_some(t50 - base);
                }
                if theta_s >= self.burn.theta_e {
                    // 着火遅れが排気弁の開きを越える：燃えない（S-10 の手順 3．失火とは別に記録する）
                    self.burn.phase = 3;
                    self.burn.late = true;
                    self.burn.eta_b = 0.0;
                    self.acc.late = true;
                    self.acc.eta_b = 0.0;
                }
                self.acc.theta_s = theta_s;
                self.acc.theta_e = self.burn.theta_e;
            }
        }
        // 燃焼の始まり：Wiebe の燃えた割合が種の大きさに達したら，その時点の x_b の大きさの種を作って 2 ゾーンにする（S-09 の手順 2）
        let xb_now = if self.burn.phase == 1 { wiebe_fraction(&cb, th.min(self.burn.theta_e), self.burn.theta_s, self.burn.dtb) } else { 0.0 };
        if self.burn.phase == 1 && th >= self.burn.theta_e && xb_now < cb.seed {
            // 小さな燃焼（S-10 の手順 3）：燃焼の終わりまでに燃えた割合が種の大きさに届かない．2 ゾーンにせず，1 ゾーンのまま x_b(θ_e) の分の組成を移す（U は変えない）
            let st = self.st;
            let m = self.q[MU];
            let yhat = hat_y(rg, &st.y_u, st.y_u[4]); // 種と同じく CO は未燃部の値
            for k in 0..NY {
                self.q[YU + k] = (1.0 - xb_now) * self.q[YU + k] + xb_now * m * yhat[k]; // E-Z06
            }
            self.burn.phase = 3;
            self.burn.eta_b = xb_now; // E-X03
            self.acc.eta_b = xb_now;
            self.state(th, omega, &crate::gas::Gas::air(), real)?;
            return Ok(());
        }
        if self.burn.phase == 1 && th >= self.burn.theta_s && xb_now >= cb.seed {
            let st = self.st;
            let m = self.q[MU];
            let s = rg.entropy(st.t_u, st.rho_u, &st.y_u, &mut self.warm_u)?;
            let yhat = hat_y(rg, &st.y_u, st.y_u[4]); // 種の CO は未燃部の値
            let eps = xb_now.clamp(cb.seed, 0.5);
            for k in 0..NY {
                self.q[YU + k] *= 1.0 - eps;
                self.q[YB + k] = eps * m * yhat[k]; // E-Z06
            }
            self.made[0] += eps * m * (yhat[4] - st.y_u[4]);
            self.q[MU] = (1.0 - eps) * m;
            self.q[MB] = eps * m;
            self.q[SU] = (1.0 - eps) * m * s;
            // E-Z11：U を変えないので，既燃部の比 enthalpy は 2 ゾーンの方程式から h_u + O(ε) になる
            self.st.two = true;
            self.st.t_b = 0.0;
            self.burn.phase = 2;
            self.state(th, omega, &crate::gas::Gas::air(), real)?;
            self.burn.start_iters = self.st.iters;
        }
        Ok(())
    }

    /// 段の源の項（S-09 の手順 3，6）：壁の熱（E-Y01〜E-Y04）と，燃える速さ（E-X06，E-Z01，E-Z02，E-Z05，E-Z06）．
    pub(crate) fn sources(&mut self, th: f64, omega: f64, wgt: f64, dt: f64, real: &Option<RealGas>, closed: bool) -> Result<(), ThermoFail> {
        let st = self.st;
        if st.t_u > 1200.0 && self.burn.phase == 2 {
            self.burn.hot_unburned = true;
        }
        if st.two {
            self.burn.t_b_max = self.burn.t_b_max.max(st.t_b);
        }
        self.acc.p_max = self.acc.p_max.max(st.p);
        if let Some(w) = self.cfg.wall {
            let (mu, mb) = if st.two { (self.q[MU], self.q[MB]) } else { (self.q[MU], 0.0) };
            let (q, qu, _) = wall_heat(&w, &self.cfg.geom, st.v, st.p, omega, mu, st.t_u, mb, st.t_b, if st.two { st.v_u } else { st.v }, self.wref, closed);
            self.k[UU] -= q;
            if st.two {
                self.k[SU] -= qu / st.t_u; // E-Y03 による未燃部のエントロピー
            }
            self.acc.q_wall += wgt * dt * q;
            self.heat_sum += wgt * dt * q;
        }
        if let Some(inj) = self.cfg.injection {
            let rg = real.as_ref().ok_or(ThermoFail::OutOfRange)?;
            let r_inj = injection_rate(&Injection { m_inj: self.m_cmd, ..inj }, self.inj_on, omega);
            let ev = self.q[FL].max(0.0) / inj.tau_ev; // E-I03
            self.k[FL] += r_inj - ev; // E-I01
            self.acc.m_inj += wgt * dt * r_inj;
            self.inj_sum += wgt * dt * r_inj;
            if ev > 0.0 {
                // 気化した燃料は未燃部（1 ゾーンなら筒内）の燃料の蒸気になり，h_{f,l} を持ち込む（E-Z03）
                self.k[MU] += ev;
                self.k[YU + 1] += ev;
                self.k[UU] += ev * self.h_fl;
                if st.two {
                    // S-11 の手順 4 の 3：T_u dS_u = dU_u + p dV_u − ĝ_f dm_f．燃料の蒸気が無ければ誤り（ln 0 を作らない）
                    let g = rg.fuel_gibbs_partial(st.t_u, st.rho_u, &st.y_u).ok_or(ThermoFail::OutOfRange)?;
                    self.k[SU] += ev * (self.h_fl - g) / st.t_u;
                }
            }
        }
        let (Some(cb), Some(rg)) = (self.cfg.combustion, real.as_ref()) else { return Ok(()) };
        if self.burn.ik_active {
            self.k[IK] += 1.0 / ignition_delay(&cb, st.p, st.t_u); // E-Q02
        }
        if self.burn.phase == 2 && st.two {
            let r = burn_rate(&cb, self.q[MU], th, self.burn.theta_s, self.burn.theta_e, self.burn.dtb, omega);
            if r > 0.0 {
                // 移る質量の CO は既燃部の拘束しない平衡の値（E-R09），NO は未燃部の値
                let mb = self.q[MB];
                let yb: [f64; NY] = std::array::from_fn(|k| self.q[YB + k] / mb);
                let n = rg.equilibrium(st.t_b, mb / st.v_b, &yb, &mut self.warm_eq)?; // E-R09
                let y_co_e = n[crate::thermo::CO] * crate::thermo::molar_mass(crate::thermo::CO);
                let yhat = hat_y(rg, &st.y_u, y_co_e);
                let su = self.q[SU] / self.q[MU];
                self.k[MU] -= r; // E-Z01
                self.k[MB] += r; // E-Z02
                for k in 0..NY {
                    self.k[YU + k] -= r * st.y_u[k]; // E-Z05
                    self.k[YB + k] += r * yhat[k]; // E-Z06
                }
                self.k[SU] -= r * su;
                self.made[0] += wgt * dt * r * (yhat[4] - st.y_u[4]);
            }
        }
        Ok(())
    }

    /// 既燃部（1 ゾーンなら燃焼の後の筒内）の CO と NO を進める（S-09 の手順 5．E-R10）．変化の質量 [kg] を返す．
    pub(crate) fn react(&mut self, dt: f64, rg: &RealGas) -> Result<[f64; 2], ThermoFail> {
        let st = self.st;
        let (base, m, t, rho) = if st.two {
            let mb = self.q[MB];
            (YB, mb, st.t_b, mb / st.v_b)
        } else if self.burn.phase == 3 && self.cfg.combustion.is_some() {
            (YU, self.q[MU], st.t_u, st.rho_u)
        } else {
            return Ok([0.0; 2]);
        };
        let mut y: [f64; NY] = std::array::from_fn(|k| self.q[base + k] / m);
        let (co0, no0) = (self.q[base + 4], self.q[base + 5]);
        crate::chem::react(rg, t, rho, &mut y, dt, &mut self.warm_eq)?; // E-R10
        self.q[base + 4] = m * y[4];
        self.q[base + 5] = m * y[5];
        Ok([self.q[base + 4] - co0, self.q[base + 5] - no0])
    }

    /// 燃焼の状態．
    pub fn burn_state(&self) -> BurnState {
        self.burn
    }
    /// 作ってからの壁への熱 [J]（段の重みで積算）．
    pub fn heat_total(&self) -> f64 {
        self.heat_sum
    }

    /// 既燃部の比エントロピー（テストで等エントロピーを確かめる）．2 ゾーンでなければ NaN．
    pub fn burned_entropy(&mut self, gas: &Gas, real: &Option<RealGas>) -> f64 {
        if !self.st.two {
            return f64::NAN;
        }
        let mb = self.q[MB];
        let yb: [f64; NY] = std::array::from_fn(|k| self.q[YB + k] / mb);
        let rho = mb / self.st.v_b;
        match real {
            None => s_ideal(gas, self.st.t_b, rho),
            Some(rg) => rg.entropy(self.st.t_b, rho, &yb, &mut self.warm_b).unwrap_or(f64::NAN),
        }
    }

    /// 筒内の質量，全内部エネルギー，成分の質量（2 つのゾーンの和）．
    pub fn totals(&self) -> (f64, f64, [f64; NY]) {
        (self.q[MU] + self.q[MB], self.q[UU], std::array::from_fn(|k| self.q[YU + k] + self.q[YB + k]))
    }

    /// その段の原始の量．
    pub fn state_now(&self) -> CylinderState {
        self.st
    }

    /// 筒内の気体と液体の燃料の化学エネルギー $E_{ch}$ [J]（E-LB11．S-30 の手順 2 の 4）：未燃部と既燃部のそれぞれで，その時点の拘束した平衡の組成と
    /// S-29 の低位発熱量から．`hv` は `RealGas::heating_values` の値（10 種のモルあたりの値 [J/mol] と，燃料の蒸気の値 [J/kg]）．
    pub fn chem_energy(&self, rg: &RealGas, hv: &([f64; crate::thermo::NS], f64)) -> Result<f64, ThermoFail> {
        let st = self.st;
        let mut w = Warm::default();
        let mut e = 0.0;
        // 未燃部（1 ゾーンなら筒内の全部）
        let zone = |m: f64, t: f64, rho: f64, y: [f64; NY], w: &mut Warm| -> Result<f64, ThermoFail> {
            if m <= 0.0 {
                return Ok(0.0);
            }
            let n = rg.composition(t, rho, &y, w)?;
            Ok(m * (y[1] * hv.1 + n.iter().zip(&hv.0).map(|(n, q)| n * q).sum::<f64>())) // E-LB11
        };
        e += zone(self.q[MU], st.t_u, st.rho_u, st.y_u, &mut w)?;
        if st.two && self.q[MB] > 0.0 {
            let mb = self.q[MB];
            let yb: [f64; NY] = std::array::from_fn(|k| self.q[YB + k] / mb);
            e += zone(mb, st.t_b, mb / st.v_b, yb, &mut w)?;
        }
        // 液体の燃料：H_u = H_{u,f} − h_fg
        let h_fg = self.cfg.injection.map(|i| i.h_fg).unwrap_or(0.0);
        e += self.q[FL] * (hv.1 - h_fg);
        Ok(e)
    }

    /// 作ってからの仕事 $\int p\,dV$ [J]（段の重みで積算）．
    pub fn work_total(&self) -> f64 {
        self.work_sum
    }

    /// 最後に終わったサイクルの記録．
    pub fn last_cycle(&self) -> Option<CycleRecord> {
        self.last
    }

    /// ノックの指標 $I_K$（S-12）．
    pub fn knock_index(&self) -> f64 {
        self.q[IK]
    }

    /// 既燃部の質量 [kg] と組成（1 ゾーンなら 0）．
    pub fn burned_mass(&self) -> f64 {
        self.q[MB]
    }
    pub fn burned_composition(&self) -> [f64; NY] {
        let mb = self.q[MB];
        std::array::from_fn(|k| if mb > 0.0 { self.q[YB + k] / mb } else { 0.0 })
    }

    /// 筒内の液体の燃料の質量 [kg]，その比 enthalpy $h_{f,l}$ [J/kg]，作ってから噴いた質量 [kg]（S-11）．
    pub fn liquid_fuel(&self) -> f64 {
        self.q[FL]
    }
    pub fn liquid_enthalpy(&self) -> f64 {
        self.h_fl
    }
    pub fn injected_total(&self) -> f64 {
        self.inj_sum
    }
    /// 液体の燃料を置く（テストで初めの状態を作るとき）．
    pub fn set_liquid_fuel(&mut self, m: f64) {
        self.q[FL] = m;
    }

    /// 噴射の出来事（S-11 の手順 2）：ステップの初めの気筒のクランク角 `th` で，噴射の期間の中かを決める．境目までの残りが `tol` より小さければ越えたものとする．
    /// 最後の噴射の指令 $m_{ref}$ と噴射量 $m_{inj}$ [kg]（E-N03，E-N04）．
    pub fn injection_command(&self) -> (f64, f64) {
        (self.m_ref, self.m_cmd)
    }

    pub(crate) fn inj_event(&mut self, th: f64, tol: f64) {
        let Some(inj) = self.cfg.injection else { return };
        let pos = (th - inj.theta_inj).rem_euclid(CYCLE);
        let on = pos < inj.dtheta_inj - tol || pos > CYCLE - tol;
        if on && !self.inj_on {
            self.acc.inj_s = th;
            // E-N03，E-N04：噴射量の指令（補正 0，ばらつき 1．S-15 の手順 3）
            self.m_ref = match inj.phi_target.map(|p| self.phi_override.unwrap_or(p)) {
                Some(phi) if self.afst.is_finite() && self.afst > 0.0 => phi * self.m_a_last.max(0.0) / self.afst, // E-N03
                _ => inj.m_inj,
            };
            self.m_cmd = self.fuel_mult * self.m_ref; // E-N04（倍率は系が決める．制御が無ければ 1）
        }
        if !on && self.inj_on {
            self.acc.inj_e = th;
        }
        self.inj_on = on;
    }

    /// 次の噴射の境目（始まりか終わり）までの気筒のクランク角 [rad]（S-11 の手順 2 の 1，4）．
    pub(crate) fn inj_next(&self, th: f64, tol: f64) -> Option<f64> {
        let inj = self.cfg.injection?;
        let d = |b: f64| {
            let d = (b - th).rem_euclid(CYCLE);
            if d < tol || d > CYCLE - tol {
                d + CYCLE
            } else {
                d
            }
        };
        Some(d(inj.theta_inj).min(d(inj.theta_inj + inj.dtheta_inj)))
    }

    /// 次の燃焼の出来事（点火，種，燃焼の終わり，指標の止め）までの気筒のクランク角 [rad]．ステップをその角度でちょうど切る（出来事の時の状態を
    /// 気筒ごとの刻みの位置によらず同じにする．S-13 の K-91 の対称のため）．`tol` より近い出来事は越えたものとする．無ければ `None`．
    pub(crate) fn burn_next(&self, th: f64, tol: f64) -> Option<f64> {
        let cb = self.cfg.combustion?;
        let b = &self.burn;
        let mut ev: [f64; 4] = [f64::NAN; 4];
        if b.phase != 1 && b.phase != 2 {
            // 上死点での瞬間の燃焼（S-30）では，点火の代わりに上死点でちょうど切る
            ev[0] = if matches!(cb.forced, Some(ForcedBurn::Tdc { .. })) { b.ign_base } else { b.ign_next };
        }
        if b.phase == 1 {
            ev[1] = b.theta_s + b.dtb * (-(1.0 - cb.seed).ln() / cb.a_w).powf(1.0 / (cb.m_w + 1.0)); // x_b = δ になる角度（E-X04 の逆）
        }
        if b.phase == 1 || b.phase == 2 {
            ev[2] = b.theta_e;
        }
        if b.ik_active {
            ev[3] = b.ik_stop;
        }
        ev.iter().filter(|x| x.is_finite()).map(|x| x - th).filter(|&d| d > tol).fold(None, |m: Option<f64>, d| Some(m.map_or(d, |m| m.min(d))))
    }

    /// 最近の N_REC サイクルの記録（古い順．S-10 の手順 1）．
    pub fn cycle_series(&self) -> impl Iterator<Item = &CycleRecord> {
        self.series.iter()
    }

    /// 最近の `n` サイクルの IMEP の系列の分類（S-10 の手順 2）．記録が `n` より少ないか `n` が 4 より小さければ `None`．
    pub fn cycle_class(&self, n: usize, eps: f64) -> Option<CycleClass> {
        if n > self.series.len() {
            return None;
        }
        let x: Vec<f64> = self.series.iter().skip(self.series.len() - n).map(|r| r.imep).collect();
        classify(&x, eps)
    }
}

/// E-Z06，E-Z14：未燃部から既燃部へ移る質量の組成 $\hat Y$．空気は既燃ガスの空気由来に，燃料の蒸気は $b_O \ge b_C$ を満たす分まで既燃ガスの燃料由来になる．CO は `y_co`，NO は未燃部の値．
pub fn hat_y(rg: &RealGas, y_u: &[f64; NY], y_co: f64) -> [f64; NY] {
    let (ya, yf, yba, ybf) = (y_u[0].max(0.0), y_u[1].max(0.0), y_u[2].max(0.0), y_u[3].max(0.0));
    let ok = |y: f64| {
        let (b, _, _, _) = rg.elements(&[0.0, 0.0, ya + yba, ybf + y, 0.0, 0.0]);
        b[2] >= b[0]
    };
    let yc = if ok(yf) {
        yf
    } else {
        let (mut lo, mut hi) = (0.0, yf);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if ok(mid) { lo = mid } else { hi = mid }
        }
        lo
    }; // E-Z14
    [0.0, yf - yc, ya + yba, ybf + yc, y_co, y_u[5]] // E-Z06
}

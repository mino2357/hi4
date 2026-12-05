//! 運転点 1 つを，標準の設定（S-31）から周期定常の近くまで回して，指標を 1 行で出す（リリースの作成で回す．何本も同時に走らせて表にする）．
//! 使い方：point key=value ...（省いたものは標準の設定の値）
//!   kind=na|turbo  rpm=3000  cycles=40  psi=1（吸気の開口の比）  name=ラベル  every=0（途中の経過を出す間隔．0 なら出さない）
//!   p_target=150（kPa）  psi_wg=1  kp=2  kwg=0.2  ic=1  cr=10  cfl=0.8  cat=1  wall=900（排気の壁温 K．0 なら壁の熱なし）
//!   cb=9.5  cdel=1.4（燃焼の定数 C_b，C_d）  octane=95  phi=1  enrich=1  margin=0.9  th50=8（θ_50 の目標 °）
//!   in_shift=0  ex_shift=0（カムの位相 °．正で遅らせる）  cdv_in=0.7  cdv_ex=0.7  lift_in=9  lift_ex=9（mm）  dur_in=240  dur_ex=240（°）
use hi4_core::{CamPhase, Inline4, Intercooler};
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::time::Instant;

fn main() {
    let kv: BTreeMap<String, String> = std::env::args().skip(1).filter_map(|a| a.split_once('=').map(|(k, v)| (k.to_string(), v.to_string()))).collect();
    let f = |k: &str| kv.get(k).and_then(|v| v.parse::<f64>().ok());
    let turbo = kv.get("kind").is_none_or(|s| s == "turbo");
    // 試作：scav_beta=（既燃ガスを多めに出す）  scav_sc=（吸気が排気へ抜ける割合）
    if let Some(x) = f("scav_beta") {
        hi4_core::system::SCAV_BETA.store(x.to_bits(), std::sync::atomic::Ordering::Relaxed);
    }
    if let Some(x) = f("scav_sc") {
        hi4_core::system::SCAV_SC.store(x.to_bits(), std::sync::atomic::Ordering::Relaxed);
    }
    // 試作：knock_xb=0.9（ノックの指標を，燃えた割合がこの値に達した角度で止める）
    if let Some(x) = f("knock_xb") {
        hi4_core::cylinder::KNOCK_XB.store(x.to_bits(), std::sync::atomic::Ordering::Relaxed);
    }
    // 試作：wallsplit=0|1|2（未燃部が触れる壁の面積の割合：質量，体積，体積の 2/3 乗）
    if let Some(m) = f("wallsplit") {
        hi4_core::cylinder::WALL_SPLIT.store(m as u8, std::sync::atomic::Ordering::Relaxed);
    }
    let rpm = f("rpm").unwrap_or(3000.0);
    let cycles = f("cycles").map(|x| x as usize).unwrap_or(if turbo { 60 } else { 40 });
    let every = f("every").map(|x| x as usize).unwrap_or(0);
    let name = kv.get("name").cloned().unwrap_or_default();
    let mut e = if turbo { Inline4::standard_turbo() } else { Inline4::standard_na() };
    e.rpm = rpm;
    e.losses = true;
    if let Some(x) = f("psi") {
        e.intake_psi = x;
    }
    if let Some(x) = f("cfl") {
        e.cfl = x;
    }
    if f("cat") == Some(0.0) {
        e.catalyst = None;
    }
    if let Some(x) = f("wall") {
        e.exhaust_wall = (x > 0.0).then_some(x);
    }
    if f("enrich") == Some(0.0) {
        e.exhaust_limit = None;
    }
    if let Some(x) = f("cr") {
        e.cylinder.geom.cr = x;
    }
    if let Some(c) = e.cylinder.combustion.as_mut() {
        if let Some(x) = f("cb") {
            c.c_b = x;
        }
        if let Some(x) = f("cdel") {
            c.c_d = x;
        }
        if let Some(x) = f("octane") {
            c.octane = x;
        }
        if let Some(ctl) = c.control.as_mut() {
            if let Some(x) = f("margin") {
                ctl.margin = x;
            }
            if let Some(x) = f("th50") {
                ctl.theta50 = x.to_radians();
            }
        }
    }
    if let (Some(x), Some(i)) = (f("phi"), e.cylinder.injection.as_mut()) {
        i.phi_target = Some(x);
        if let Some(l) = e.exhaust_limit.as_mut() {
            l.phi_set = x;
        }
    }
    for (v, shift, cd, lift, dur) in [(&mut e.cylinder.intake, f("in_shift"), f("cdv_in"), f("lift_in"), f("dur_in")), (&mut e.cylinder.exhaust, f("ex_shift"), f("cdv_ex"), f("lift_ex"), f("dur_ex"))] {
        if let Some(x) = shift {
            v.phase = CamPhase::Fixed(x.to_radians());
        }
        if let Some(x) = cd {
            v.cd = x;
        }
        if let Some(x) = lift {
            v.lmax = x * 1e-3;
        }
        if let Some(x) = dur {
            v.duration = x.to_radians();
        }
    }
    if let Some(t) = e.turbo.as_mut() {
        if let Some(x) = f("p_target") {
            t.p_target = x * 1e3;
        }
        if let Some(x) = f("psi_wg") {
            t.psi_wg = x;
        }
        // 試作：コンプレッサの定数（comp_kl は仕事の係数の傾き）
        if let Some(x) = f("comp_kl") {
            hi4_core::system::COMP_KL.store(x.to_bits(), std::sync::atomic::Ordering::Relaxed);
        }
        if let Some(x) = f("comp_psi0") {
            t.comp.psi_0 = x;
        }
        if let Some(x) = f("comp_h") {
            t.comp.h = x;
        }
        if let Some(x) = f("comp_w") {
            t.comp.w = x;
        }
        if let Some(x) = f("comp_d") {
            t.comp.d_c = x * 1e-3;
        }
        if let Some(x) = f("awg_scale") {
            t.a_wg_max *= x;
        }
        if let Some(x) = f("comp_sigma") {
            t.comp.sigma = x;
        }
        if let Some(x) = f("turb_an") {
            t.turb.a_n = x * 1e-4;
            t.turb.a_r = 2.0 * x * 1e-4;
        }
        // 試作：boost_up=1 で，過給圧をスロットルの前で測る
        if f("boost_up") == Some(1.0) {
            t.boost_upstream = true;
        }
        if let Some(x) = f("kp") {
            t.k_p = x;
        }
        if let Some(x) = f("kwg") {
            t.k_wg = x;
        }
        if let Some(x) = f("ic") {
            t.intercooler = (x != 0.0).then(Intercooler::default);
        }
    }
    let g = e.cylinder.geom;
    let vd = PI * g.bore * g.bore * g.stroke;
    let tail = e.sound_ends().map(|x| x[0]);
    let has_ic = e.turbo.is_some_and(|t| t.intercooler.is_some());
    let mut s = match e.build() {
        Ok(s) => s,
        Err(err) => {
            println!("name={name} error={err:?}");
            return;
        }
    };
    let period = 4.0 * PI / (rpm * PI / 30.0);
    let t0 = Instant::now();
    let mut hist: Vec<(f64, f64)> = vec![];
    let bmep_target = f("bmep").filter(|_| turbo).map(|x| x * 1e6);
    let mut psi_now = e.intake_psi;
    let n_s = 720;
    // 最後のサイクルに読む量（1° ごと）
    let (mut tu_max, mut p_st, mut t_st) = (0.0f64, 0.0, 0.0);
    let (mut p2, mut t2, mut p1, mut t1, mut p3, mut t3, mut p4) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    let (mut eta_c, mut m_c) = (0.0, 0.0);
    let (mut m_tail, mut co, mut no, mut t_col_m, mut m_col) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for k in 1..=cycles {
        let last = k == cycles;
        if !last {
            if let Err(err) = s.step(period) {
                println!("name={name} error={err:?} cycle={k}");
                return;
            }
        } else {
            for _ in 0..n_s {
                if let Err(err) = s.step(period / n_s as f64) {
                    println!("name={name} error={err:?} cycle={k}");
                    return;
                }
                let c = s.cylinder(0).state_now();
                if c.two {
                    tu_max = tu_max.max(c.t_u);
                }
                let v0 = s.volume_state(0);
                p_st += v0.p;
                t_st += v0.t;
                if turbo {
                    let (v1, v2, v3, v4) = (s.volume_state(1), s.volume_state(2), s.volume_state(3), s.volume_state(4));
                    p1 += v1.p;
                    t1 += v1.t;
                    p2 += v2.p;
                    t2 += v2.t;
                    p3 += v3.p;
                    t3 += v3.t;
                    p4 += v4.p;
                    let cs = s.compressor_state(0);
                    eta_c += cs.mdot.max(0.0) * cs.eta;
                    m_c += cs.mdot.max(0.0);
                }
                if let Some((pi, left)) = tail {
                    let p = s.pipe(pi);
                    let w = p.prim(if left { 0 } else { p.n() - 1 });
                    let m = (w.rho * w.u).max(0.0);
                    m_tail += m;
                    co += m * w.y[4];
                    no += m * w.y[5];
                }
                let (i_col, w) = (s.pipe(9).n() / 2, s.pipe(9).prim(s.pipe(9).n() / 2));
                t_col_m += w.rho * w.u * s.pipe(9).temperature(i_col);
                m_col += w.rho * w.u;
            }
            if s.loss_series().count() < k {
                let _ = s.step_once(f64::INFINITY);
            }
        }
        let r = *s.loss_series().last().expect("損失の内訳");
        let pb = s.boost_series().last().map_or(s.volume_state(0).p, |b| b.p_boost);
        hist.push((r.w_brake / vd, pb));
        if let (Some(bt), false) = (bmep_target, last) {
            psi_now = (psi_now * (0.3 * (bt - r.w_brake / vd) / bt).clamp(-0.3, 0.3).exp()).clamp(1e-3, 1.0);
            s.set_link_psi(0, true, psi_now).expect("スロットル");
        }
        if every > 0 && k % every == 0 {
            let rec = s.cylinder(0).cycle_series().last().copied().expect("記録");
            eprintln!("{name} cycle {k}: BMEP {:.4} MPa，過給圧 {:.2} kPa，点火 {:.2}°，I_K {:.3}", r.w_brake / vd / 1e6, pb / 1e3, rec.theta_ign.to_degrees(), rec.ik_e);
        }
    }
    let r = *s.loss_series().last().expect("損失の内訳");
    let recs: Vec<_> = (0..4).map(|i| *s.cylinder(i).cycle_series().last().expect("記録")).collect();
    let mean = |f: &dyn Fn(&hi4_core::CycleRecord) -> f64| recs.iter().map(f).sum::<f64>() / 4.0;
    let m_fuel: f64 = recs.iter().map(|x| x.m_inj).sum();
    let b = s.boost_series().last().copied();
    let a_max = s.boost_control().map(|c| c.a_max).unwrap_or(1.0);
    let n = n_s as f64;
    let nb = hist.len();
    let (d_bmep, d_pb) = if nb > 5 { ((hist[nb - 1].0 - hist[nb - 6].0) / hist[nb - 1].0, (hist[nb - 1].1 - hist[nb - 6].1) / 1e3) } else { (f64::NAN, f64::NAN) };
    let pc = |x: f64| 100.0 * x / r.e_fuel;
    let mut out: Vec<(&str, String)> = vec![
        ("name", name.clone()),
        ("kind", if turbo { "turbo".into() } else { "na".into() }),
        ("rpm", format!("{rpm:.0}")),
        ("psi", format!("{psi_now:.5}")),
        ("cycles", format!("{cycles}")),
        ("s_per_cycle", format!("{:.2}", t0.elapsed().as_secs_f64() / cycles as f64)),
        ("bmep_MPa", format!("{:.4}", r.w_brake / vd / 1e6)),
        ("imep_net_MPa", format!("{:.4}", r.w_ind / vd / 1e6)),
        ("pmep_MPa", format!("{:.4}", r.w_pump / vd / 1e6)),
        ("fmep_MPa", format!("{:.4}", r.w_fric / vd / 1e6)),
        ("torque_Nm", format!("{:.1}", r.w_brake / (4.0 * PI))),
        ("bte_pct", format!("{:.2}", pc(r.w_brake))),
        ("bsfc_g_kWh", format!("{:.1}", m_fuel * 1e3 / (r.w_brake / 3.6e6))),
        ("ign_deg", format!("{:.2}", mean(&|x| x.theta_ign).to_degrees())),
        ("th50_deg", format!("{:.2}", mean(&|x| x.theta_50.unwrap_or(f64::NAN)).to_degrees())),
        ("ik_max", format!("{:.3}", recs.iter().map(|x| x.ik_e).fold(0.0, f64::max))),
        ("delay_deg", format!("{:.1}", mean(&|x| x.theta_s - x.theta_ign).to_degrees())),
        ("burn_deg", format!("{:.1}", mean(&|x| x.theta_e - x.theta_s).to_degrees())),
        ("burn1090_deg", format!("{:.1}", 0.496 * mean(&|x| x.theta_e - x.theta_s).to_degrees())),
        ("s_l", format!("{:.3}", mean(&|x| x.s_l))),
        ("eta_b", format!("{:.4}", mean(&|x| x.eta_b))),
        ("pmax_MPa", format!("{:.2}", mean(&|x| x.p_max) / 1e6)),
        ("tu_max_K", format!("{tu_max:.0}")),
        ("t_ivc_K", format!("{:.1}", mean(&|x| x.t_ivc))),
        ("xb_ivc", format!("{:.4}", mean(&|x| x.xb_ivc))),
        ("tr", format!("{:.4}", mean(&|x| x.tr))),
        ("m_sc_mg", format!("{:.2}", mean(&|x| x.m_sc) * 1e6)),
        ("eta_v_atm", format!("{:.4}", mean(&|x| x.eta_v_atm))),
        ("eta_v_tank", format!("{:.4}", mean(&|x| x.eta_v_tank))),
        ("phi_cyl", format!("{:.4}", mean(&|x| x.phi_c))),
        ("fuel_mg", format!("{:.2}", m_fuel * 1e6)),
        ("p_surge_kPa", format!("{:.2}", p_st / n / 1e3)),
        ("t_surge_K", format!("{:.1}", t_st / n)),
        ("q_cyl_pct", format!("{:.2}", pc(r.q_cyl))),
        ("q_pipe_pct", format!("{:.2}", pc(r.q_pipe))),
        ("dh_sens_pct", format!("{:.2}", pc(r.dh_sens))),
        ("e_ub_pct", format!("{:.2}", pc(r.e_ub()))),
        ("fric_pct", format!("{:.2}", pc(r.w_fric))),
        ("eps_res_pct", format!("{:.2}", pc(r.eps_res))),
        ("t_collector_K", format!("{:.0}", t_col_m / m_col)),
        ("co_tail", format!("{:.3e}", co / m_tail)),
        ("no_tail", format!("{:.3e}", no / m_tail)),
        ("d_bmep_5cyc", format!("{d_bmep:+.2e}")),
        ("d_pboost_5cyc_kPa", format!("{d_pb:+.2}")),
    ];
    if turbo {
        let g_air = 1.4f64;
        let (pr, tr1, tr2) = (p2 / p1, t1 / n, t2 / n);
        out.extend([
            ("p_boost_kPa", format!("{:.2}", b.map_or(f64::NAN, |b| b.p_boost / 1e3))),
            ("wg", format!("{:.3}", b.map_or(f64::NAN, |b| b.a_wg / a_max))),
            ("n_tc_krpm", format!("{:.1}", b.map_or(f64::NAN, |b| b.omega * 30.0 / PI / 1e3))),
            ("p_comp_out_kPa", format!("{:.2}", p2 / n / 1e3)),
            ("t_comp_out_K", format!("{:.1}", tr2)),
            ("pr_comp", format!("{pr:.3}")),
            ("eta_c_map", format!("{:.3}", eta_c / m_c)),
            ("eta_c_from_T", format!("{:.3}", tr1 * (pr.powf((g_air - 1.0) / g_air) - 1.0) / (tr2 - tr1))),
            ("mdot_c_kg_s", format!("{:.4}", m_c / n)),
            ("p3_kPa", format!("{:.2}", p3 / n / 1e3)),
            ("t3_K", format!("{:.0}", t3 / n)),
            ("pr_turb", format!("{:.3}", p3 / p4)),
            ("ic", format!("{}", has_ic as u8)),
        ]);
    }
    println!("{}", out.iter().map(|(k, v)| format!("{k}={v}")).collect::<Vec<_>>().join(" "));
}

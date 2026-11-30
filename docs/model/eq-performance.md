---
node: 運転と指標
source: D-18 R-18 R-20 R-35
---

# 式：性能の指標

比で定義する指標は，分母が $0$ のとき（燃料を止めた，全部の気筒が失火した，回転が止まった）は値を出さず「無い」と記録する（$0$ や有限でない値を入れない）．

$\oint$ は 1 サイクル（クランク角で $4\pi$）の積分．$t_{cyc} = \oint dt$ は 1 サイクルの時間，$\bar\omega = 4\pi/t_{cyc}$．熱勘定と効率の分解（E-A09〜E-A26）は周期定常が前提で，周期定常でないときに気体，クランク軸，過給機の軸，液体の燃料にたまる分は，保存の誤差（E-A15）に入る．

### E-A01：図示平均有効圧（気筒ごと）
- defines: IMEP
- role: 出力
- uses: p_cyl dVdth Vd

```math
\mathrm{IMEP} = \frac{1}{V_d}\oint p\,dV
```

### E-A02：軸トルク（1 サイクルの平均）
- defines: T_brake
- uses: W_brk

```math
T_b = \frac{W_b}{4\pi}
```

### E-A03：正味平均有効圧
- defines: BMEP
- role: 出力
- uses: T_brake Vd

```math
\mathrm{BMEP} = \frac{4\pi\,T_b}{4 V_d}
```

### E-A04：軸出力
- defines: P_brake
- uses: W_brk omega

```math
P_b = \frac{W_b}{t_{cyc}}
```

### E-A05：燃料の質量流量（1 サイクルの平均）
- defines: mdot_f
- uses: m_cmd omega

```math
\dot m_f = \frac{\bar\omega}{4\pi}\sum_{n=1}^{4} m_{inj,n}
```

### E-A06：燃料消費率
- defines: BSFC
- role: 出力
- uses: mdot_f P_brake

```math
\mathrm{BSFC} = \frac{\dot m_f}{P_b}
```

### E-A07：正味熱効率
- defines: eta_th
- role: 出力
- uses: W_brk E_fuel

```math
\eta_{th} = \frac{W_b}{E_f}
```

### E-A08：体積効率（気筒ごと）
- defines: eta_v
- role: 出力
- uses: mY_u rho_ref Vd

```math
\eta_v = \frac{\text{吸気弁が閉じた時点に筒内に残った未燃の空気の質量}}{\rho_{ref}\,V_d}
```

### E-A09：供給した燃料の発熱量
- defines: E_fuel
- uses: m_cmd LHV

```math
E_f = H_u \sum_{n=1}^{4} m_{inj,n}
```

### E-A10：図示仕事
- defines: W_ind
- uses: p_cyl dVdth

```math
W_i = \sum_{n=1}^{4} \oint p_n\,dV_n
```

### E-A11：ポンプ仕事（排気行程と吸気行程の分）
- defines: W_pump
- uses: p_cyl dVdth th_n

```math
W_p = \sum_{n=1}^{4} \int_{\text{排気行程と吸気行程}} p_n\,dV_n
```

### E-A12：摩擦の仕事
- defines: W_fric
- uses: T_f theta

```math
W_f = \oint T_f\,d\theta
```

### E-A13：筒内の壁への熱
- defines: Q_cylw
- uses: Qw_c

```math
Q_{w,c} = \sum_{n=1}^{4} \oint \dot Q_{w,n}\,dt
```

### E-A14：管と容積の壁への熱
- defines: Q_pipew
- uses: q_w Ai Qw_V

```math
Q_{w,p} = -\oint \Big(\sum_{\text{セル}} q_w A_i + \sum_{\text{容積}} \dot Q_{w,V}\Big)\,dt
```

### E-A15：熱勘定（保存の誤差を定める）
- defines: eps_res
- role: 出力
- uses: E_fuel W_brk W_fric W_ftc Q_cylw Q_pipew dH_sens E_ub
- kind: 釣り合い

```math
E_f = W_b + W_f + W_{f,tc} + Q_{w,c} + Q_{w,p} + \Delta H_s + E_{ub} + \epsilon_{res}
```

### E-A16：タービンの仕事
- defines: W_turb
- uses: P_t

```math
W_t = \oint P_t\,dt
```

### E-A17：軸の仕事（動力計が受け取る仕事．回転が自由のときは $\oint T_L\,d\theta$ に等しい（E-D03）．回転が一定のときは，回転数を保つのに要るトルクの仕事）
- defines: W_brk
- uses: T_g T_in T_f I_eng omega theta

```math
W_b = \oint \left(T_g + T_{in} - T_f - I\,\frac{d\omega}{dt}\right) d\theta
```

### E-A18：過給機の軸の損失（軸受で系の外へ出る分）
- defines: W_ftc
- uses: eta_m W_turb

```math
W_{f,tc} = (1 - \eta_m)\,W_t
```

### E-A19：未燃損失（系の境界を出る気体の化学エネルギー．2 つの内訳の和）
- defines: E_ub
- uses: E_ubf E_ubg

```math
E_{ub} = E_{ub,f} + E_{ub,g}
```

### E-A20：排気の顕熱（境界を出入りする全 enthalpy の正味の流出から，液体の燃料が持ち込む分と，化学エネルギーの分を除く．$\dot m_b H_b$ は管端の面の流束のエネルギーの成分に断面積を掛けたもの）
- defines: dH_sens
- uses: Fend A E_fuel E_ub m_cmd h_fl

```math
\Delta H_s = \oint \sum_b \dot m_b H_b\,dt - h_{f,l}\sum_{n=1}^{4} m_{inj,n} + E_f - E_{ub}
```

### E-A21：未燃損失のうち，未燃の燃料の分（燃料の蒸気のまま出た分．$b$ は系の境界（尾管の出口，吸気口），$\dot m_b$ は外へ出る向きが正，$H_{u,f}$ は燃料の蒸気の低位発熱量）
- defines: E_ubf
- uses: Fend A Y LHV_k

```math
E_{ub,f} = \oint \sum_b \dot m_b\,Y_f\,H_{u,f}\,dt
```

### E-A22：未燃損失のうち，燃料の蒸気を除く気体の分（CO，$\mathrm{H_2}$ など．$H_{u,i}$ は 10 種の低位発熱量）
- defines: E_ubg
- uses: Fend A Y n_rest LHV_k

```math
E_{ub,g} = \oint \sum_b \dot m_b\,(1 - Y_f)\sum_i w_i H_{u,i}\,dt
```

### E-A23：燃焼の効率
- defines: eta_comb
- uses: E_ub E_fuel

```math
\eta_{comb} = 1 - \frac{E_{ub}}{E_f}
```

### E-A24：図示の効率（圧縮行程と膨張行程．壁への熱，排気の顕熱，燃焼の時期による損失をまとめて含む）
- defines: eta_ig
- uses: W_ind W_pump E_fuel E_ub

```math
\eta_{ig} = \frac{W_i - W_p}{E_f - E_{ub}}
```

### E-A25：ガス交換の効率（過給で吸気の圧力が排気の圧力より高いと $W_p \gt 0$ で，$1$ を超える）
- defines: eta_ge
- role: 出力
- uses: W_ind W_pump

```math
\eta_{ge} = \frac{W_i}{W_i - W_p}
```

### E-A26：機関の機械効率（過給機の軸の機械効率 $\eta_m$ とは別の量）
- defines: eta_me
- role: 出力
- uses: W_brk W_ind

```math
\eta_{me} = \frac{W_b}{W_i}
```

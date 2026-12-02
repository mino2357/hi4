---
node: 容積
source: D-07 R-07
---

# 式：容積（状態が変わる容器．流速を持たない）

組成の表し方（燃料の蒸気の $Y_f$ と，それ以外の 10 種の $w_i$）は，熱物性の式（`eq-thermo.md` の冒頭）と同じ．

$j$ は，つながっている管端の面．$c$ は，つながっている部品（コンプレッサ，タービン，ウェイストゲート，再循環弁）．部品の流れ $\dot m_c$，$\dot H_c$ は容積へ入る向きが正．コンプレッサの項は，固定の入口の容積と出口の容積のそれぞれに，符号つきの $\dot m_c$（入口 → 出口が正）で書く：質量は出口の容積へ $+\dot m_c$，入口の容積へ $-\dot m_c$．成分は出口へ $+\dot m_c Y_k^{up}$，入口へ $-\dot m_c Y_k^{up}$（$Y_k^{up}$ は $\dot m_c \ge 0$ で入口の容積，$\dot m_c \lt 0$ で出口の容積の値）．エネルギーは出口の容積へ $+\dot m_c h_{up} + \mathbf{1}_{\dot m_c \ge 0} P_c$，入口の容積へ $-\dot m_c h_{up} + \mathbf{1}_{\dot m_c \lt 0} P_c$（$h_{up}$ は E-C07，$P_c$ は E-C08．2 つの和はいつも $+P_c$．$\dot m_c \ge 0$ では出口の項が $\dot m_c h_{02}$ になる．符号つきの $\dot m_c$ を「下流へ $\dot m_c h_{02}$，上流へ $-\dot m_c h_{up}$」に入れると，逆流で和が $-P_c$ になるので使わない．2026-12-02）．タービン，ウェイストゲート，再循環弁は，上流の容積が失う数と下流の容積が受け取る数が同じ（タービンの下流は $\dot H_{t,out}$（E-T09，E-W09），上流は $-\dot m_t h_{03}$．ウェイストゲートと再循環弁は上流の容積の $H_0$．成分は上流の容積の値）．$\dot m_j$，$\dot m_j H_j$，$\dot m_j Y_{k,j}$ は，管端の面の流束 $\hat F_{end}$ に管の断面積を掛けたもの（容積へ入る向きが正．管が失う数と同じ数）．

### E-V01：質量
- defines: m_V
- uses: Fend mdot_c mdot_t mdot_wg mdot_rv
- kind: 釣り合い

```math
\frac{dm}{dt} = \sum_j \dot m_j + \sum_c \dot m_c
```

### E-V02：エネルギー
- defines: me_V
- uses: Fend Qw_V mdot_c h02 Hd_t_out mdot_t mdot_wg mdot_rv H0V
- kind: 釣り合い

```math
\frac{d(m e)}{dt} = \sum_j \dot m_j H_j + \sum_c \dot H_c + \dot Q_{w,V}
```

### E-V03：成分（CO と NO は容積の中でも反応で変わる）
- defines: mY_V
- uses: Fend mdot_c mdot_t mdot_wg mdot_rv Y_V omega_kV V_V
- kind: 釣り合い

```math
\frac{d(m Y_k)}{dt} = \sum_j \dot m_j Y_{k,j} + \sum_c \dot m_c\,Y_k^{\text{上流}} + V\,\dot\omega_{k,V}
```

### E-V04：比内部エネルギー
- defines: e_V
- uses: me_V m_V

```math
e_V = \frac{m e}{m}
```

### E-V05：質量分率
- defines: Y_V
- uses: mY_V m_V

```math
Y_{k,V} = \frac{m Y_k}{m}
```

### E-V06：温度（内部エネルギーからの逆算）
- defines: T_V
- uses: e_V Y_V ek n_rest_V

```math
Y_{f,V}\,e_f(T_V) + (1 - Y_{f,V})\sum_{i} w_{i,V}\,e_i(T_V) = e_V
```

### E-V07：よどみ密度
- defines: rho0
- uses: m_V V_V

```math
\rho_0 = \frac{m}{V}
```

### E-V08：よどみ圧
- defines: p0
- uses: rho0 Y_V Rk T_V n_rest_V

```math
p_0 = \rho_0\,R_V\,T_V, \qquad R_V = Y_{f,V} R_f + (1 - Y_{f,V})\sum_{i} w_{i,V} R_i
```

### E-V09：よどみ音速
- defines: a0
- uses: Y_V Rk ek T_V n_rest_V

```math
a_0 = \sqrt{\gamma_V R_V T_V}
```

### E-V10：壁からの熱
- defines: Qw_V
- uses: hcV AwV TwV T_V

```math
\dot Q_{w,V} = h_{c,V}\,A_{w,V}\,(T_{w,V} - T_V)
```

### E-V11：よどみの比全 enthalpy（流速を持たないので，比 enthalpy に等しい．生成 enthalpy を含む絶対の値）
- defines: H0V
- uses: e_V p0 rho0

```math
H_0 = e_V + \frac{p_0}{\rho_0}
```

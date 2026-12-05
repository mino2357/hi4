---
node: 筒内の壁
source: D-11 R-13
---

# 式：筒内の壁への熱

### E-Y01：熱伝達率（Woschni 1967．係数と指数は Heywood の教科書の形．$p$ は Pa，$B$ は m，$\bar T$ は K，$w$ は m/s．$p_r$，$V_r$，$T_r$ は吸気弁が閉じた時点の筒内の圧力，体積，温度．吸気弁が閉じてから排気弁が開くまでは $C_1 = 2.28$，$C_2 = 3.24\times10^{-3}\ \text{m/(s·K)}$，ガス交換の間は $C_1 = 6.18$，$C_2 = 0$．速度の下限は置かない）
- defines: h_wo
- uses: C_hw Bore p_cyl T_u T_b m_u m_b omega Stroke V_cyl Vd

```math
h_w = C_h \cdot 3.26\,B^{-0.2}\left(\frac{p}{1000}\right)^{0.8}\bar T^{-0.55}\,w^{0.8}, \qquad w = C_1\,\frac{S\lvert\omega\rvert}{\pi} + C_2\,\frac{V_d T_r}{p_r V_r}\max\!\left(0,\ p - p_r\Big(\frac{V_r}{V}\Big)^{1.33}\right)
```

### E-Y02：壁への熱（全体．2 つのゾーンの和．1 ゾーンのときは $h_w A_{w,c}(T - T_{w,c})$）
- defines: Qw_c
- uses: Qw_u Qw_b

```math
\dot Q_w = \dot Q_u + \dot Q_b
```

### E-Y03：未燃部の分（未燃部は自分の温度差を持つ．壁の面積は体積の割合で分ける）
- defines: Qw_u
- uses: h_wo A_wc V_u V_cyl T_u T_wc

```math
\dot Q_u = h_w A_{w,c}\,\frac{V_u}{V}\,(T_u - T_{w,c})
```

### E-Y04：既燃部の分（既燃部は自分の温度差を持つ．壁の面積は体積の割合で分ける．$V_u + V_b = V$（E-Z07））
- defines: Qw_b
- uses: h_wo A_wc V_b V_cyl T_b T_wc

```math
\dot Q_b = h_w A_{w,c}\,\frac{V_b}{V}\,(T_b - T_{w,c})
```

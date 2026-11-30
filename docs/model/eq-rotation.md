---
node: 回転系
source: D-14 R-19
---

# 式：回転系と動力計

### E-D01：クランク角
- defines: theta
- uses: omega

```math
\frac{d\theta}{dt} = \omega
```

### E-D02：角速度（回転数を一定に保つ運転）
- defines: omega
- uses:
- variant: 回転=一定

```math
\frac{d\omega}{dt} = 0
```

### E-D03：角速度（回転数が自由な運転）
- defines: omega
- uses: I_eng T_g T_in T_f T_L
- kind: 釣り合い
- variant: 回転=自由

```math
I\,\frac{d\omega}{dt} = T_g + T_{in} - T_f - T_L
```

### E-D04：ガス圧によるトルク
- defines: T_g
- uses: p_cyl p_cc dVdth

```math
T_g = \sum_{n=1}^{4} (p_n - p_{cc})\,\frac{dV_n}{d\theta}
```

### E-D05：往復質量の慣性によるトルク
- defines: T_in
- uses: m_rec x_p omega

```math
T_{in} = -\sum_{n=1}^{4} m_{rec}\,\frac{d^2 x_{p,n}}{dt^2}\,\frac{dx_{p,n}}{d\theta}
```

### E-D06：摩擦のトルク（Chen と Flynn 1965 の形の摩擦平均有効圧．$p_{max,n}$ は気筒 $n$ の，直前に終わったサイクルの筒内圧の最大（初めは大気圧）．$V_d$ は 1 気筒の行程容積．$\operatorname{sgn}(0) = 0$）
- defines: T_f
- uses: omega p_cyl Stroke Vd F_fr0 F_fr1 F_fr2

```math
T_f = \operatorname{sgn}(\omega)\,\frac{V_d}{4\pi}\sum_{n=1}^{4}\left(F_0 + F_1\,p_{max,n} + F_2\,\frac{S\lvert\omega\rvert}{\pi}\right)
```

### E-D07：動力計のトルク（回転数を保つ制御は，比例と積分．または，与えた値）
- defines: T_L
- uses: omega omega_tgt K_pd I_T T_Lset

```math
T_L = K_{p,d}\,(\omega - \omega_{target}) + I_T \quad \text{または} \quad T_L = T_{L,set}
```

### E-D08：動力計の制御の積分の項（初めは $0$）
- defines: I_T
- uses: omega omega_tgt K_id

```math
\frac{dI_T}{dt} = K_{i,d}\,(\omega - \omega_{target})
```

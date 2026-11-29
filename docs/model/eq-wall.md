---
node: 壁
source: D-03 R-04 R-05 R-09 R-10 R-32
---

# 式：壁面の摩擦と熱伝達

### E-F01：Reynolds 数
- defines: Re
- uses: rho u D mu

```math
Re = \frac{\rho \lvert u\rvert D}{\mu}
```

### E-F02：摩擦係数（$Re \gt 0$ のときだけ使う．$Re = 0$ では E-F03，E-F04 が積の形で有限の値を出す）
- defines: f
- uses: Re kf fRe

```math
f = k_f \times \begin{cases} (f\,Re)_{lam}/Re & 0 \lt Re < 2300 \\ 0.0791\,Re^{-1/4} & Re \ge 2300 \end{cases}
```

### E-F03：壁面のせん断応力（層流は $f$ を通さずに書く．$u = 0$ で厳密に $0$）
- defines: tau_w
- uses: f rho u Re kf fRe mu D

```math
\tau_w = \begin{cases} k_f\,(f\,Re)_{lam}\,\dfrac{\mu\,u}{2D} & Re < 2300 \\[1.5ex] f\,\tfrac12\,\rho\,u\,\lvert u\rvert & Re \ge 2300 \end{cases}
```

### E-F04：熱伝達率（Reynolds–Colburn の相似．下限は層流の Nusselt 数 3.66．層流は $f\rho\lvert u\rvert = k_f (f\,Re)_{lam}\,\mu/D$ の形で書くので，$u = 0$ でも有限）
- defines: h_c
- uses: f rho u Re kf fRe cv Rgas Pr kh mu D

```math
h_c = k_h \times \max\!\left(\frac{G}{2}\,c_p\,Pr^{-2/3},\ \ 3.66\,\frac{c_p\,\mu}{Pr\,D}\right), \qquad G = \begin{cases} k_f\,(f\,Re)_{lam}\,\dfrac{\mu}{D} & Re < 2300 \\ f\,\rho\lvert u\rvert & Re \ge 2300 \end{cases}, \qquad c_p = c_v + R
```

### E-F05：壁からの熱流束
- defines: q_w
- uses: h_c Tw T

```math
q_w = h_c\,(T_w - T)
```

### E-U00：壁温（固定）
- defines: Tw
- uses:
- variant: 壁温=固定

```math
\frac{dT_w}{dt} = 0
```

### E-U01：壁温（壁の熱容量）
- defines: Tw
- uses: Cw q_w Ai he Ae Tamb
- kind: 釣り合い
- variant: 壁温=熱容量

```math
C_w\,\frac{dT_w}{dt} = -q_w A_i - h_e A_e\,(T_w - T_{amb})
```

### E-U02：壁温（触媒の担体．軸方向の熱伝導を含む）
- defines: Tw
- uses: C_mono q_w Ai G_s he Ae Tamb
- kind: 釣り合い
- variant: 壁温=触媒の担体

```math
C_{mono}\,\frac{dT_{w,i}}{dt} = -q_{w,i} A_i + G_s\,(T_{w,i+1} - 2T_{w,i} + T_{w,i-1}) - h_e A_e\,(T_{w,i} - T_{amb})
```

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

### E-F02：摩擦係数（$Re \gt 0$ のときだけ使う．$Re = 0$ では E-F03，E-F04 が積の形で有限の値を出す．層流と乱流は $Re$ が 2100〜4000 の間で 3 次式の重み $w$ で混ぜる：$w = 3\tau^2 - 2\tau^3$，$\tau = (Re - 2100)/1900$ を $[0, 1]$ に切る．$f$ は Fanning の係数（$\tau_w = f\,\tfrac12\rho u^2$）．外部のレビュー 3 の P1-4-1．2026-11-30）
- defines: f
- uses: Re kf fRe

```math
f = k_f \left[(1 - w)\,\frac{(f\,Re)_{lam}}{Re} + w\,0.0791\,Re^{-1/4}\right]
```

### E-F03：壁面のせん断応力（層流の項は $f$ を通さずに書く．$u = 0$ で厳密に $0$．$w$ は E-F02 の重み）
- defines: tau_w
- uses: f rho u Re kf fRe mu D

```math
\tau_w = (1 - w)\,k_f\,(f\,Re)_{lam}\,\frac{\mu\,u}{2D} + w\,k_f\,0.0791\,Re^{-1/4}\,\tfrac12\,\rho\,u\,\lvert u\rvert
```

### E-F04：熱伝達率（層流は，十分に発達した円管の壁温が一定のときの Nusselt 数 3.66．乱流は Reynolds–Colburn の相似で，下限は層流の値．$u = 0$ でも有限．$w$ は E-F02 の重み）
- defines: h_c
- uses: f rho u Re cv Rgas Pr kh mu D

```math
h_c = k_h \left[(1 - w)\,h_{lam} + w\,\max\!\left(\frac{f_t}{2}\,\rho\lvert u\rvert c_p\,Pr^{-2/3},\ h_{lam}\right)\right], \qquad h_{lam} = 3.66\,\frac{c_p\,\mu}{Pr\,D}, \quad f_t = k_f\,0.0791\,Re^{-1/4}, \quad c_p = c_v + R
```

### E-F05：壁からの熱流束
- defines: q_w
- uses: h_c Tw T

```math
q_w = h_c\,(T_w - T)
```

### E-F06：粘性係数（6 成分の気体．Sutherland の式．空気の定数を既燃ガスにも使う．外部のレビュー 3 の P1-4-2．2026-11-30）
- defines: mu
- uses: T mu_ref T_mu S_mu
- variant: 粘性=Sutherland

```math
\mu = \mu_{ref}\left(\frac{T}{T_{\mu}}\right)^{3/2}\frac{T_{\mu} + S_{\mu}}{T + S_{\mu}}
```

### E-F07：粘性係数（比熱が一定の検証用の気体．一定）
- defines: mu
- uses: mu0
- variant: 粘性=一定

```math
\mu = \mu_0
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

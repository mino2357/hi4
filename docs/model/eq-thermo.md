---
node: 熱物性
source: D-04 R-06
---

# 式：熱物性（管と容積で共通）

気体を，燃料の蒸気（質量分率 $Y_f$）と，それ以外に分ける．それ以外の部分の組成は，10 種（$\mathrm{CO_2}$，$\mathrm{H_2O}$，$\mathrm{N_2}$，$\mathrm{O_2}$，$\mathrm{CO}$，$\mathrm{H_2}$，$\mathrm{H}$，$\mathrm{O}$，$\mathrm{OH}$，$\mathrm{NO}$）の質量分率 $w_i$（$\sum_i w_i = 1$）で表す．CO と NO の $w_i$ は運んでいる $Y_{\mathrm{CO}}$，$Y_{\mathrm{NO}}$ から，残りの 8 種は拘束した平衡（E-R02）から決まる．平衡に入れる元素（C，H，O，N）の量は，未燃の空気，既燃ガスの空気由来，既燃ガスの燃料由来の 3 成分から数える（未燃の空気を含む．燃料の蒸気は含めない）．$e_i$，$R_i$ は種 $i$ の値．検証用の「比熱が一定の単一の気体」では，$w_i$ は変わらない．

### E-H01：温度（内部エネルギーからの逆算）
- defines: T
- uses: e Y ek n_rest

```math
Y_f\,e_f(T) + (1 - Y_f)\sum_{i} w_i\,e_i(T) = e
```

### E-H02：混合気の気体定数
- defines: Rgas
- uses: Y Rk n_rest

```math
R = Y_f R_f + (1 - Y_f)\sum_{i} w_i R_i
```

### E-H03：状態方程式
- defines: p
- uses: rho Rgas T

```math
p = \rho R T
```

### E-H04：定積比熱（組成を凍結した値）
- defines: cv
- uses: Y ek T n_rest

```math
c_v = Y_f\,\frac{de_f}{dT} + (1 - Y_f)\sum_{i} w_i\,\frac{de_i}{dT}
```

### E-H05：比熱比
- defines: gam
- uses: cv Rgas

```math
\gamma = \frac{c_v + R}{c_v}
```

### E-H06：音速（組成を凍結した値）
- defines: a
- uses: gam Rgas T

```math
a = \sqrt{\gamma R T}
```

### E-H07：比全 enthalpy
- defines: Htot
- uses: Etot p rho

```math
H = E + \frac{p}{\rho}
```

---
node: 合流部
source: D-07 R-08
---

# 式：合流部（流れの向きと枝管の角度による損失を扱う形）

容積による合流部（切替の「容積」）は，容積の式（E-V01〜E-V11）をそのまま使うので，ここに式は無い．向きを扱う合流部は体積を持たない点で，枝 $j$ の管端（E-E01〜E-E08，開口の比 $\psi = 1$）から見た容器になる．枝の流量 $\dot m_j$ は合流部へ入る向きが正．入る枝（$\dot m_j \gt 0$）は合流部の静圧 $p_J$ の容器へ流れ出し，出る枝は，入る流れの全圧から損失を引いたよどみ圧の容器から流れ込む．

### E-J01：全圧の損失係数（入る枝 $i$（$\dot m_i \gt 0$）と出る枝 $j$（$\dot m_j \lt 0$）の対ごと．$r \ge 0$ は流速の大きさの比で，密度が同じとして流量と断面積から求める．E-J02 の $\rho$，$u$ は入る枝 $i$ の値．$C_\theta = 1$ のとき，2 つの枝の流速のベクトルの差の動圧に等しい．まっすぐ（$\theta_{ij} = \pi$）で同じ断面積なら $r = 1$，$K_{ij} = 0$）
- defines: K_J
- uses: Fend A th_J C_J
- variant: 合流部=向きを扱う

```math
K_{ij} = 1 + r^2 - 2r\cos\!\big(C_\theta\,(\pi - \theta_{ij})\big), \qquad r = \frac{\lvert u_j\rvert}{\lvert u_i\rvert} = \frac{-\dot m_j\,A_i}{\dot m_i\,A_j}
```

### E-J02：全圧の損失
- defines: dp0_J
- uses: K_J rho u
- variant: 合流部=向きを扱う

```math
\Delta p_{0,ij} = K_{ij}\,\tfrac12\,\rho\,u^2
```

### E-J03：合流部の静圧（質量の釣り合い．体積を持たない）
- defines: p_J
- uses: Fend p0_J
- kind: 釣り合い
- variant: 合流部=向きを扱う

```math
\sum_j \dot m_j = 0
```

### E-J04：合流部の比全 enthalpy と組成（入る枝の流れの混合．入る流れが無いときは前の値のまま）
- defines: H_J
- uses: Fend
- kind: 釣り合い
- variant: 合流部=向きを扱う

```math
H_J = \frac{\sum_{i:\ \dot m_i \gt 0} \dot m_i H_i}{\sum_{i:\ \dot m_i \gt 0} \dot m_i}, \qquad Y_{k,J} = \frac{\sum_{i:\ \dot m_i \gt 0} \dot m_i Y_{k,i}}{\sum_{i:\ \dot m_i \gt 0} \dot m_i}
```

### E-J05：枝 $j$ の管端から見た容器のよどみ圧（入る枝は $p_J$．出る枝は，入る流れの全圧から全圧の損失を引いた値を，入る流量の重みで平均する．流速と密度は入る枝 $i$ の管端の値．損失係数 $K_{ij} \gt 1$ の損失もそのまま入れる（下限を置かない．外部のレビュー 3 の P0-2-1．2026-11-30）．$p_{0,J,j} \le 0$ になる流れは解けない（誤りで止める）．入る流れが無いときは $p_J$）
- defines: p0_J
- uses: p_J Fend dp0_J rho u
- variant: 合流部=向きを扱う

```math
p_{0,J,j} = \begin{cases} p_J + \dfrac{\sum_{i:\ \dot m_i \gt 0} \dot m_i \left(\tfrac12\rho_i u_i^2 - \Delta p_{0,ij}\right)}{\sum_{i:\ \dot m_i \gt 0} \dot m_i} & \dot m_j \le 0 \text{，入る流れがある} \\[2ex] p_J & \text{それ以外} \end{cases}
```

### E-J06：管端から見た容器のよどみ圧（合流部を容積で表すとき．容積のよどみ圧のまま）
- defines: p0_J
- uses: p0
- variant: 合流部=容積

```math
p_{0,J} = p_0
```

### E-J07：管端から見た容器の比全 enthalpy（合流部を容積で表すとき．容積の値のまま）
- defines: H_J
- uses: H0V
- variant: 合流部=容積

```math
H_J = H_0
```


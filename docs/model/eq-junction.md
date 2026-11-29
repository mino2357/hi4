---
node: 合流部
source: D-07 R-08
---

# 式：合流部（流れの向きと枝管の角度による損失を扱う形）

容積による合流部（切替の「容積」）は，容積の式（E-V01〜E-V10）をそのまま使うので，ここに式は無い．

### E-J01：全圧の損失係数（流入の枝 $i$ と流出の枝 $j$ の対ごと．$r$ は流速の比で，密度が同じとして流量と断面積から求める．E-J02 の $\rho$，$u$ は流入の枝 $i$ の値．$C_\theta = 1$ のとき，2 つの枝の流速のベクトルの差の動圧に等しい）
- defines: K_J
- uses: Fend A th_J C_J
- variant: 合流部=向きを扱う

```math
K_{ij} = 1 + r^2 - 2r\cos\!\big(C_\theta\,(\pi - \theta_{ij})\big), \qquad r = \frac{u_j}{u_i} = \frac{\dot m_j\,A_i}{\dot m_i\,A_j}
```

### E-J02：全圧の損失
- defines: dp0_J
- uses: K_J rho u
- variant: 合流部=向きを扱う

```math
\Delta p_{0,ij} = K_{ij}\,\tfrac12\,\rho\,u^2
```

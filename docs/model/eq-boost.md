---
node: 過給圧
source: D-18 R-27
---

# 式：過給圧の制御

### E-B01：過給圧（1 サイクルの平均）
- defines: p_boost
- uses: p_st

```math
\bar p_{boost} = \frac{1}{T}\oint p_{st}\,dt
```

### E-B02：ウェイストゲートの面積（1 サイクルごとに，過給圧と目標の差に比例して増減する．$k$ はサイクルの番号．初めの値は簡易計算の $A_{wg}^{(0)}$）
- defines: A_wg
- uses: p_boost p_target A_wg_max k_wg

```math
A_{wg}^{(k+1)} = \operatorname{clip}\!\left(A_{wg}^{(k)} + k_{wg}\,A_{wg,max}\,\frac{\bar p_{boost}^{(k)} - p_{target}}{p_{target}},\ 0,\ A_{wg,max}\right)
```

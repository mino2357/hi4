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

### E-B02：ウェイストゲートの面積の，積分の状態（1 サイクルごとに，過給圧と目標の差に比例して増減する．$k$ はサイクルの番号．初めの値は簡易計算の $A_{wg}^{(0)}$．$0$ と最大の面積で切った値を状態にするので，面積が端に張り付いている間に積み過ぎない．スロットルの開口の比が下限 $\psi_{wg}$ より小さいサイクルは，状態を動かさない）
- defines: A_wg_i
- uses: p_boost p_target A_wg_max k_wg psi_th psi_wg

```math
A_{I}^{(k+1)} = \begin{cases} \operatorname{clip}\!\left(A_{I}^{(k)} + k_{wg}\,A_{wg,max}\,\dfrac{\bar p_{boost}^{(k)} - p_{target}}{p_{target}},\ 0,\ A_{wg,max}\right) & \psi_{th} \ge \psi_{wg} \\[2ex] A_{I}^{(k)} & \psi_{th} \lt \psi_{wg} \end{cases}
```

### E-B03：ウェイストゲートの面積（積分の状態に，過給圧と目標の差に比例する項を足す．比例のゲイン $k_p$ が $0$ なら，積分だけの制御．スロットルの開口の比が下限 $\psi_{wg}$ より小さいサイクルは，開け切る．$\psi_{wg} = 0$ なら，いつも制御する．過給圧はスロットルの後（サージタンク）で測るので，スロットルを絞ったまま制御すると（$\psi_{wg} \le \psi_{th} \lt 1$），スロットルの前の圧力は目標より高くなる．スロットルの前の圧力を目標に合わせる制御は，この式には無い）
- defines: A_wg
- uses: A_wg_i p_boost p_target A_wg_max k_p psi_th psi_wg

```math
A_{wg}^{(k+1)} = \begin{cases} \operatorname{clip}\!\left(A_{I}^{(k+1)} + k_{p}\,A_{wg,max}\,\dfrac{\bar p_{boost}^{(k)} - p_{target}}{p_{target}},\ 0,\ A_{wg,max}\right) & \psi_{th} \ge \psi_{wg} \\[2ex] A_{wg,max} & \psi_{th} \lt \psi_{wg} \end{cases}
```

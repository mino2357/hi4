---
node: ウェイストゲート
source: D-08 R-26
---

# 式：ウェイストゲート

### E-G01：ウェイストゲートの流量（逆向きは出口の容積から．$\Psi$ はいつも $r \le 1$ で使う）
- defines: mdot_wg
- uses: A_wg p03 T03 p4 T4 Psi

```math
\dot m_{wg} = \begin{cases} A_{wg}\,\dfrac{p_{03}}{\sqrt{R T_{03}}}\,\Psi\!\left(\dfrac{p_4}{p_{03}}\right) & p_{03} \ge p_4 \\[2ex] -A_{wg}\,\dfrac{p_4}{\sqrt{R T_4}}\,\Psi\!\left(\dfrac{p_{03}}{p_4}\right) & p_{03} \lt p_4 \end{cases}
```

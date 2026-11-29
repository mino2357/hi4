---
node: ウェイストゲート
source: D-08 R-26
---

# 式：ウェイストゲート

### E-G01：ウェイストゲートの流量
- defines: mdot_wg
- uses: A_wg p03 T03 p4 Psi

```math
\dot m_{wg} = A_{wg}\,\frac{p_{03}}{\sqrt{R T_{03}}}\,\Psi\!\left(\frac{p_4}{p_{03}}\right)
```

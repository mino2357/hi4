---
node: 軸
source: D-17 R-27
---

# 式：過給機の軸

### E-S01：軸の運動方程式（トルクの形．$\omega_{tc} \gt 0$ では $P/\omega_{tc}$．$\omega_{tc} = 0$ では極限で，$P_c/\omega_{tc} = 0$（E-C08 は $\omega_{tc}^2$ に比例），$P_t/\omega_{tc} = \eta_{t,max}\,\dfrac{D_t}{C_s\,\nu_{opt}}\,\dot m_t\,\Delta h_s$（E-T06 の速度比 $\nu \to 0$ の傾き．twin-scroll では流れごとの和）．軸は逆に回らない：$\omega_{tc} = 0$ で右辺が負なら $d\omega_{tc}/dt = 0$）
- defines: omega_tc
- uses: I_tc eta_m P_t P_c

```math
I_{tc}\,\frac{d\omega_{tc}}{dt} = \frac{\eta_m P_t - P_c}{\omega_{tc}}
```

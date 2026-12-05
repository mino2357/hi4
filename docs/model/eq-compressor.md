---
node: コンプレッサ
source: D-15 R-25
---

# 式：コンプレッサ

### E-C01：修正流量
- defines: mdot_corr
- role: 出力
- uses: mdot_c T01 p01 T_ref p_ref

```math
\dot m_{corr} = \dot m_c\,\frac{\sqrt{T_{01}/T_{ref}}}{p_{01}/p_{ref}}
```

### E-C02：修正回転数
- defines: N_corr
- role: 出力
- uses: omega_tc T01 T_ref

```math
N_{corr} = \frac{\omega_{tc}}{\sqrt{T_{01}/T_{ref}}}
```

### E-C03：圧力比（等エントロピーの圧縮の出口の状態から）
- defines: Pi_c
- uses: h02s T01 p01

```math
s\big(T_{02s},\ p_{01}\Pi_c\big) = s\big(T_{01},\ p_{01}\big), \qquad h(T_{02s}) = h_{02s}
```

### E-C04：効率（置かずに，仕事と揚程から導く．出力．流量係数だけの関数で，回転数によらない．$\lambda_c = 0$ のときは $0$ とする．揚程係数が正の全部の流量係数で $\eta_c \lt 1$ になる定数だけを，設定として受け付ける）
- defines: eta_c
- role: 出力
- uses: Psi_c lambda_c

```math
\eta_c = \frac{\Psi_c}{2\lambda_c} \qquad \Big( = \frac{h_{02s} - h_{01}}{h_{02} - h_{01}} \quad \text{順方向で } U_c \gt 0 \text{ のとき}\Big)
```

### E-C05：流量の運動方程式
- defines: mdot_c
- uses: p01 Pi_c p2 L_c A_c
- assumes: コンプレッサの流量=状態量

```math
\frac{L_c}{A_c}\,\frac{d\dot m_c}{dt} = p_{01}\,\Pi_c - p_2
```

### E-C06：等エントロピーの圧縮の出口の比 enthalpy（揚程係数の定義）
- defines: h02s
- uses: h01 Psi_c U_c

```math
h_{02s} = h_{01} + \Psi_c\,\tfrac12 U_c^2
```

### E-C07：出口の比 enthalpy（翼車がする仕事．Euler の式．逆流（$\dot m_c \lt 0$）では，出口の容積の気体 $h_2$ が翼車を通って入口の容積へ戻るので，風上は $h_2$）
- defines: h02
- uses: h01 h2 lambda_c U_c mdot_c

```math
h_{02} = h_{up} + \lambda_c\,U_c^2, \qquad h_{up} = \begin{cases} h_{01} & \dot m_c \ge 0 \\ h_2 & \dot m_c \lt 0 \end{cases}
```

### E-C08：動力（翼車は流れの向きによらず気体に仕事をするので，$P_c \ge 0$）
- defines: P_c
- kind: 釣り合い
- uses: mdot_c lambda_c U_c

```math
P_c = \lvert\dot m_c\rvert\,\lambda_c\,U_c^2
```

### E-C09：翼の先端の周速
- defines: U_c
- uses: D_c omega_tc

```math
U_c = \tfrac12 D_c\,\omega_{tc}
```

### E-C10：流量係数（$U_c = 0$ のときは $\dot m_c$ の符号の無限大（$\dot m_c = 0$ なら $0$）として E-C11 の上下限に入れる）
- defines: Phi_c
- uses: mdot_c p01 T01 D_c U_c

```math
\Phi_c = \frac{\dot m_c}{\rho_{01}\,\frac{\pi}{4} D_c^2\,U_c}, \qquad \rho_{01} = \frac{p_{01}}{R\,T_{01}}
```

### E-C11：揚程係数の曲線（Moore と Greitzer 1986 の 3 次式．逆流の側まで定義される．大流量の側で負にならず，逆流の側で発散しないように，$0$ と $\Psi_0 + 2H$（3 次式の山の高さ）の間に収める）
- defines: Psi_c
- uses: Phi_c Psi_0 H_psi W_phi
- assumes: コンプレッサの流量=状態量

```math
\Psi_c = \operatorname{clip}\!\left(\Psi_0 + H\left[1 + \frac32\left(\frac{\Phi_c}{W} - 1\right) - \frac12\left(\frac{\Phi_c}{W} - 1\right)^3\right],\ 0,\ \Psi_0 + 2H\right)
```

### E-C12：仕事の係数（翼車がする仕事 ÷ 周速の 2 乗．後ろ向きの翼の Euler の式の形：流量が増えると，出口の周方向の速度が減り，仕事が減る．$k_\lambda = 0$（既定）なら，流量によらず $\sigma_c$．逆流の側（$\Phi_c \lt 0$）は $\sigma_c$．負にしない）
- defines: lambda_c
- uses: sigma_c k_lam Phi_c

```math
\lambda_c = \max\!\big(\sigma_c - k_\lambda\max(\Phi_c,\ 0),\ 0\big)
```

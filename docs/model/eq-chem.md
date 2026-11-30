---
node: 化学
source: D-23 D-24 R-13 R-17
---

# 式：既燃ガスの化学（筒内，管，容積で共通）

管と容積と筒内で運ぶ成分は，基底の 4 成分（未燃の空気，燃料の蒸気，既燃ガスの空気由来，既燃ガスの燃料由来．質量分率の和は $1$）と，その中の内訳の CO と NO の質量分率．反応で変わるのは内訳の CO と NO だけで，基底の 4 成分と元素の量は反応で変わらない．種は 10 種（$\mathrm{CO_2}$，$\mathrm{H_2O}$，$\mathrm{N_2}$，$\mathrm{O_2}$，$\mathrm{CO}$，$\mathrm{H_2}$，$\mathrm{H}$，$\mathrm{O}$，$\mathrm{OH}$，$\mathrm{NO}$）．元素の量 $b_j$（C，H，O，N）は，燃料の蒸気を除く基底の 3 成分から決まる．与えた $n_{\mathrm{CO}}$，$n_{\mathrm{NO}}$ が元素の量から作れる範囲（$n_{\mathrm{CO}} \le b_{\mathrm{C}}$，$n_{\mathrm{NO}} \le b_{\mathrm{N}}$，$n_{\mathrm{CO}} + n_{\mathrm{NO}} \le b_{\mathrm{O}}$）を数値の誤差で外れたときは，その範囲に縮めてから平衡を解き，縮めた量を記録する．酸素が足りず炭素を全部 $\mathrm{CO_2}$ にできないとき（$2b_{\mathrm{C}} - n_{\mathrm{CO}} + n_{\mathrm{NO}} \gt b_{\mathrm{O}}$）は，$n_{\mathrm{CO}}$ を作れる最小の量まで上げる（段階 1b の実装で見つけた．2026-11-30）．平衡と反応速度は，場所ごとに同じ関数で求める：管のセル（E-R01〜E-R05），容積（E-R06，E-R11，E-R12），未燃部（E-R07．温度が低いので反応速度は入れない），既燃部（E-R08〜E-R10）．導出は D-23，D-24．

### E-R01：拘束しない平衡（管のセル）（反応速度の式の基準）
- defines: c_eq
- uses: T p Y g0

```math
\min_{n}\ \sum_i n_i\left[\mu_i^{\circ}(T) + \bar R T \ln\frac{x_i\,p}{p^{\circ}}\right] \qquad \text{subject to} \quad \sum_i a_{ji} n_i = b_j, \quad n_i \ge 0
```

### E-R02：拘束した平衡（管のセル．CO と NO は反応速度の式で決まった量．残りの 8 種を定める）
- defines: n_rest
- uses: T p Y g0
- assumes: 既燃ガスの化学=拘束した平衡と反応速度

```math
\min_{n}\ G(T, p, n) \qquad \text{subject to} \quad \sum_i a_{ji} n_i = b_j, \quad n_{\mathrm{CO}},\ n_{\mathrm{NO}} \text{ は与えた値}, \quad n_i \ge 0
```

### E-R03：CO の反応速度（管のセル）（割り算の無い形．平衡の CO が $0$ でも特異にならない．時間積分は，係数をステップの初めの値に固定して指数の形で厳密に進める：$[\mathrm{CO}]^{n+1} = [\mathrm{CO}]_e + ([\mathrm{CO}]^n - [\mathrm{CO}]_e)\,e^{-\lambda_{\mathrm{CO}}\Delta t}$．刻みによらず負にならない）
- defines: wCO
- uses: c_eq k_rate Y rho

```math
\dot w_{\mathrm{CO}} = \lambda_{\mathrm{CO}}\big([\mathrm{CO}]_e - [\mathrm{CO}]\big), \qquad \lambda_{\mathrm{CO}} = k_a^{+}[\mathrm{OH}]_e + k_c^{-}[\mathrm{O_2}]_e
```

### E-R04：NO の反応速度（管のセル）（拡大 Zeldovich 機構．N は準定常．平衡の NO が $0$ に近づいても割り算が特異にならない形．分母が $0$ のときは $\dot w_{\mathrm{NO}} = 0$．時間積分は後退 Euler で，根は $[\mathrm{NO}]^n$ と $[\mathrm{NO}]_e$ の間に 1 つだけある）
- defines: wNO
- uses: c_eq k_rate Y rho

```math
\dot w_{\mathrm{NO}} = \frac{2R_1 S\,\big([\mathrm{NO}]_e^2 - [\mathrm{NO}]^2\big)}{S\,[\mathrm{NO}]_e^2 + R_1[\mathrm{NO}]}, \qquad R_1 = k_1^{+}[\mathrm{O}]_e[\mathrm{N_2}]_e, \quad S = k_2^{-}[\mathrm{O}]_e + k_3^{-}[\mathrm{H}]_e
```

### E-R05：成分の生成の速さ（管のセル）（反応で変わるのは内訳の CO と NO だけ．基底の 4 成分と元素の量は変わらない）
- defines: omega_k
- uses: wCO wNO

```math
\dot\omega_{\mathrm{CO}} = M_{\mathrm{CO}}\,\dot w_{\mathrm{CO}}, \qquad \dot\omega_{\mathrm{NO}} = M_{\mathrm{NO}}\,\dot w_{\mathrm{NO}}, \qquad \dot\omega_k = 0 \quad (k \text{ は基底の 4 成分})
```

### E-R06：拘束した平衡（容積．式は E-R02 と同じ）
- defines: n_rest_V
- uses: T_V p0 Y_V g0
- assumes: 既燃ガスの化学=拘束した平衡と反応速度

```math
\min_{n}\ G(T_V, p_0, n) \qquad \text{subject to} \quad \sum_i a_{ji} n_i = b_j, \quad n_{\mathrm{CO}},\ n_{\mathrm{NO}} \text{ は与えた値}, \quad n_i \ge 0
```

### E-R07：拘束した平衡（未燃部．式は E-R02 と同じ）
- defines: n_rest_u
- uses: T_u p_cyl mY_u m_u g0
- assumes: 既燃ガスの化学=拘束した平衡と反応速度

```math
\min_{n}\ G(T_u, p, n) \qquad \text{subject to} \quad \sum_i a_{ji} n_i = b_{j,u}, \quad n_{\mathrm{CO}},\ n_{\mathrm{NO}} \text{ は与えた値}, \quad n_i \ge 0
```

### E-R08：拘束した平衡（既燃部．式は E-R02 と同じ）
- defines: n_rest_b
- uses: T_b p_cyl mY_b m_b g0
- assumes: 既燃ガスの化学=拘束した平衡と反応速度

```math
\min_{n}\ G(T_b, p, n) \qquad \text{subject to} \quad \sum_i a_{ji} n_i = b_{j,b}, \quad n_{\mathrm{CO}},\ n_{\mathrm{NO}} \text{ は与えた値}, \quad n_i \ge 0
```

### E-R09：拘束しない平衡（既燃部．式は E-R01 と同じ）
- defines: c_eq_b
- uses: T_b p_cyl mY_b m_b g0

```math
\min_{n}\ \sum_i n_i\left[\mu_i^{\circ}(T_b) + \bar R T_b \ln\frac{x_i\,p}{p^{\circ}}\right] \qquad \text{subject to} \quad \sum_i a_{ji} n_i = b_{j,b}, \quad n_i \ge 0
```

### E-R10：CO と NO の生成の速さ（既燃部．式は E-R03〜E-R05 と同じで，既燃部の状態と E-R09 の平衡の値を使う）
- defines: omega_kb
- uses: c_eq_b k_rate mY_b m_b V_b

```math
\dot\omega_{\mathrm{CO},b} = M_{\mathrm{CO}}\,\lambda_{\mathrm{CO}}\big([\mathrm{CO}]_e - [\mathrm{CO}]\big), \qquad \dot\omega_{\mathrm{NO},b} = M_{\mathrm{NO}}\,\frac{2R_1 S\,\big([\mathrm{NO}]_e^2 - [\mathrm{NO}]^2\big)}{S\,[\mathrm{NO}]_e^2 + R_1[\mathrm{NO}]}, \qquad \dot\omega_{k,b} = 0 \quad (k \text{ は基底の 4 成分})
```

### E-R11：拘束しない平衡（容積．式は E-R01 と同じ）
- defines: c_eq_V
- uses: T_V p0 Y_V g0

```math
\min_{n}\ \sum_i n_i\left[\mu_i^{\circ}(T_V) + \bar R T_V \ln\frac{x_i\,p_0}{p^{\circ}}\right] \qquad \text{subject to} \quad \sum_i a_{ji} n_i = b_{j,V}, \quad n_i \ge 0
```

### E-R12：CO と NO の生成の速さ（容積．式は E-R03〜E-R05 と同じで，容積の状態と E-R11 の平衡の値を使う）
- defines: omega_kV
- uses: c_eq_V k_rate Y_V rho0

```math
\dot\omega_{\mathrm{CO},V} = M_{\mathrm{CO}}\,\lambda_{\mathrm{CO}}\big([\mathrm{CO}]_e - [\mathrm{CO}]\big), \qquad \dot\omega_{\mathrm{NO},V} = M_{\mathrm{NO}}\,\frac{2R_1 S\,\big([\mathrm{NO}]_e^2 - [\mathrm{NO}]^2\big)}{S\,[\mathrm{NO}]_e^2 + R_1[\mathrm{NO}]}, \qquad \dot\omega_{k,V} = 0 \quad (k \text{ は基底の 4 成分})
```

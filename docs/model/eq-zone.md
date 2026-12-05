---
node: 筒内の気体
source: D-11 D-23 R-12
---

# 式：筒内の気体（未燃部と既燃部の 2 ゾーン）

弁を通る流れは，管端の面の流束 $\hat F_{end}$（シリンダへ入る向きが正）．燃焼の前は未燃部だけ，燃焼の後は既燃部だけ．燃焼の終わりに，燃え残った未燃部を既燃部に混ぜる：$m_b \leftarrow m_b + m_u$，$U_b \leftarrow U_b + U_u$，成分も同じ（未燃部は $0$ にする）．弁の流れは，その時点にあるゾーンに入れる（ガス交換の間は筒内を一様とする）．組成の表し方（燃料の蒸気の $Y_f$ と，それ以外の 10 種の $w_i$．拘束した平衡から決める）は，未燃部も既燃部も，熱物性の式（`eq-thermo.md` の冒頭）と同じ．

### E-Z01：未燃部の質量
- defines: m_u
- uses: Fend mdot_ev mdot_b
- kind: 釣り合い
- assumes: 筒内のゾーン=2 ゾーン; ガス交換の混ざり方=完全混合

```math
\frac{dm_u}{dt} = \sum_v \dot m_v + \dot m_{ev} - \dot m_b
```

### E-Z02：既燃部の質量
- defines: m_b
- uses: mdot_b Fend
- kind: 釣り合い

```math
\frac{dm_b}{dt} = \dot m_b + \sum_v \dot m_v\big\rvert_{\text{既燃部だけのとき}}
```

### E-Z03：未燃部のエネルギー
- defines: U_u
- uses: p_cyl V_u Qw_u mdot_b h_u Fend mdot_ev h_fl
- kind: 釣り合い

```math
\frac{dU_u}{dt} = -p\,\frac{dV_u}{dt} - \dot Q_u - \dot m_b\,h_u + \sum_v \dot m_v H_v + \dot m_{ev}\,h_{f,l}
```

### E-Z04：既燃部のエネルギー
- defines: U_b
- uses: p_cyl V_b Qw_b mdot_b h_u Fend
- kind: 釣り合い

```math
\frac{dU_b}{dt} = -p\,\frac{dV_b}{dt} - \dot Q_b + \dot m_b\,h_u + \sum_v \dot m_v H_v\big\rvert_{\text{既燃部だけのとき}}
```

### E-Z05：未燃部の成分
- defines: mY_u
- uses: Fend mdot_ev mdot_b m_u
- kind: 釣り合い

```math
\frac{d(m_u Y_{k,u})}{dt} = \sum_v \dot m_v Y_{k,v} + \delta_{k,\text{燃料}}\,\dot m_{ev} - \dot m_b\,Y_{k,u}
```

### E-Z06：既燃部の成分（移ってきた質量の燃料の蒸気と空気は，既燃ガスの燃料由来と空気由来になる．ただし，既燃ガスの元素の量が $b_{\mathrm{O}} \ge b_{\mathrm{C}}$ を満たす分まで（10 種の平衡に固体の炭素と炭化水素が無いので，これを外れると平衡が解けない）．余った燃料の蒸気は，燃料の蒸気のまま既燃部に入る．CO は既燃部の平衡の値 $Y_{\mathrm{CO},e}$（E-R09）で入り，NO は未燃部の値のまま入る．混ぜてできる気体も $b_{\mathrm{O}} \ge b_{\mathrm{C}}$ を保つ（どちらの気体も満たし，元素の量は足し算なので）．当量比で $\phi \lt 2 + y/2$ のあたりまでは全部が既燃ガスになる）
- defines: mY_b
- uses: mdot_b mY_u m_u y_c c_eq_b omega_kb V_b Fend
- kind: 釣り合い

```math
\frac{d(m_b Y_{k,b})}{dt} = \dot m_b\,\hat Y_k + V_b\,\dot\omega_{k,b} + \sum_v \dot m_v Y_{k,v}\big\rvert_{\text{既燃部だけのとき}}, \qquad \hat Y_{bf} = Y_{bf,u} + y_c, \quad \hat Y_f = Y_{f,u} - y_c, \quad \hat Y_a = 0, \quad \hat Y_{ba} = Y_{ba,u} + Y_{a,u}, \quad \hat Y_{\mathrm{CO}} = Y_{\mathrm{CO},e}, \quad \hat Y_{\mathrm{NO}} = Y_{\mathrm{NO},u}
```

### E-Z14：既燃ガスになる燃料の蒸気（$b_{\mathrm{O}}$，$b_{\mathrm{C}}$ は，移ってきた質量のうち燃料の蒸気を除いた部分に $y$ を足したときの，酸素と炭素の原子の量）
- defines: y_c
- uses: mY_u m_u

```math
y_c = \max\Big\{\, y \in [0,\ Y_{f,u}] \ :\ b_{\mathrm{O}}(y) \ge b_{\mathrm{C}}(y) \,\Big\}
```

### E-Z07：体積の和（共通の圧力を定める）
- defines: p_cyl
- uses: V_u V_b V_cyl

```math
V_u + V_b = V
```

### E-Z08：未燃部の状態方程式
- defines: V_u
- uses: p_cyl m_u mY_u Rk T_u n_rest_u

```math
p\,V_u = m_u R_u T_u, \qquad R_u = Y_{f,u} R_f + (1 - Y_{f,u})\sum_{i} w_{i,u} R_i
```

### E-Z09：既燃部の状態方程式
- defines: V_b
- uses: p_cyl m_b mY_b n_rest_b T_b

```math
p\,V_b = m_b R_b T_b
```

### E-Z10：未燃部の温度（$m_u = 0$ のときは未燃部の式を止め，$T_u$ を使わない）
- defines: T_u
- uses: U_u m_u mY_u ek n_rest_u

```math
Y_{f,u}\,e_f(T_u) + (1 - Y_{f,u})\sum_{i} w_{i,u}\,e_i(T_u) = \frac{U_u}{m_u}
```

### E-Z11：既燃部の温度（組成は拘束した平衡．$m_b = 0$ のとき（燃焼の始まり）は，$U_b/m_b$ の極限として，未燃部と同じ比 enthalpy を持つ定圧の断熱火炎温度：$h_b(T_b,\ p,\ \hat Y) = h_u$）
- defines: T_b
- uses: U_b m_b mY_b n_rest_b ek h_u
- assumes: 既燃ガスの化学=拘束した平衡と反応速度

```math
e_b\big(T_b,\ p,\ \text{組成}\big) = \frac{U_b}{m_b}
```

### E-Z12：未燃部の比 enthalpy
- defines: h_u
- uses: U_u m_u p_cyl V_u

```math
h_u = \frac{U_u + p V_u}{m_u}
```

### E-Z13：吸気弁が閉じた時点の既燃ガスの割合
- defines: x_bIVC
- uses: mY_u m_u

```math
x_{b,IVC} = \left.\frac{m_u\,(Y_{ba,u} + Y_{bf,u})}{m_u}\right\rvert_{IVC}
```

## 掃気（排気弁から出る気体を，筒内の平均からずらす．設定で入れる．既定は入れない＝すぐに完全に混ざる）

筒内が 1 ゾーンで，排気弁から外へ流れているときだけ．排気弁の管端の「容器」の値（組成と比 enthalpy）を，下の $Y_{ex}$，$h_{ex}$ にする．筒内の質量，成分，エネルギーの釣り合い（E-Z01〜E-Z06）は，管端の面の流束 $\hat F_{end}$ で数えるので，変わらない．$\dot m_{in}$（吸気弁から入る流量），$\dot m_{ex}$（排気弁から出る流量）は，前の段の管端の流束の値．$x_b$ は，筒内の既燃ガスの成分の質量の割合（$Y_k$ の既燃の成分の和），$m$ は筒内の質量．

### E-Z15：既燃ガスを多めに出した組成（$\beta \ge 0$．$\beta = 0$ ですぐに完全に混ざる，$\beta \to \infty$ で完全な置換．$x_b = 0$ か $x_b = 1$ のときは $\tilde Y_k = Y_k$．倍率 $\kappa$ の上限 $m/(\dot m_{ex}\Delta t)$ は，1 ステップに出る既燃ガスが，筒内にある量を超えないため）
- defines: Yt_ex
- uses: mY_u m_u beta_sc Fend dt

```math
\tilde Y_k = \begin{cases} \dfrac{\tilde x_b}{x_b}\,Y_k & k \text{ が既燃の成分} \\[1.5ex] \dfrac{1 - \tilde x_b}{1 - x_b}\,Y_k & k \text{ が未燃の成分} \end{cases} \qquad \tilde x_b = \min(1,\ \kappa\,x_b), \qquad \kappa = \max\!\left(1,\ \min\!\left(1 + \beta,\ \frac{m}{\dot m_{ex}\,\Delta t}\right)\right)
```

### E-Z16：吸気が混ざらずに抜ける分を足した組成（$0 \le \sigma \le 1$．$\dot m_{in} \le 0$ か $\dot m_{ex} \le 0$ のときは $w = 0$．$Y_{in}$ は吸気弁の管端のセルの組成．3 つ目の上限は，1 ステップに抜ける成分が，筒内にある量を超えないため（$Y_{in,k} \gt 0$ の成分について））
- defines: Y_ex
- uses: Yt_ex sigma_sc Y_inv mY_u Fend dt

```math
Y_{ex,k} = (1 - w)\,\tilde Y_k + w\,Y_{in,k}, \qquad w = \min\!\left(1,\ \sigma\,\frac{\dot m_{in}}{\dot m_{ex}},\ \min_k\frac{m\,Y_k}{\dot m_{ex}\,\Delta t\,Y_{in,k}}\right)
```

### E-Z17：排気弁から出る気体の比 enthalpy（抜ける分は，吸気弁の管端のセルの比 enthalpy $h_{in}$ のまま出る．筒内で温められない．容器の温度は，$h(T_{ex},\ Y_{ex}) = h_{ex}$ になる $T_{ex}$）
- defines: h_ex
- role: 手順
- uses: Yt_ex Y_ex T_u h_inv

```math
h_{ex} = (1 - w)\,h(T,\ \tilde Y) + w\,h_{in}
```


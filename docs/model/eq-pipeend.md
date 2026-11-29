---
node: 管端
source: D-09 R-03
---

# 式：管端（絞りを介した容器．閉端と開放端を含む）

添字 $i$ は端のセル，$b$ は管端，$t$ は喉，$0$ は容器．$u$ は端へ向かう向きを正．流出は $u_b > 0$，流入は $u_b < 0$．容器は，容積か向きを扱う合流部．容器のよどみ圧と比全 enthalpy は $p_{0,J}$，$H_J$（容積なら $p_0$，$H_0$ のまま．E-J05〜E-J07）で，$\rho_0$，$a_0$ は容積の値（E-V07，E-V09．合流部では入る流れの混合の状態から同じ式で求める）．端の近くの波の関係（E-E02〜E-E07）は $\gamma$ を一定とした形で書く（Q-05）．面を通るエネルギーの流束（E-E08）は，管と容積と同じく，生成 enthalpy を含む絶対の比全 enthalpy で運ぶ（$\gamma$ を一定とした $\frac{\gamma}{\gamma-1}\frac{p}{\rho}$ では運ばない）．

### E-E01：開口の比（絞りの幾何学的な面積 $A_v$ は，固定の絞りでは設定の値，弁では E-L02 の値．スロットルでは $\psi = \psi_{th}$）
- defines: psi
- uses: Cd Av Av_v psi_th A
- assumes: 管端のモデル=特性曲線と定圧モデル

```math
\psi = \frac{C_d A_v}{A_p}
```

### E-E02：管の内側から届く特性曲線
- defines: u_b
- uses: rho_b p_b u a gam

```math
u_b + \frac{2 a_b}{\gamma - 1} = u_i + \frac{2 a_i}{\gamma - 1}, \qquad a_b = \sqrt{\gamma p_b/\rho_b}
```

### E-E03：管端のエントロピー（流出）と，管端のエネルギー（流入）
- defines: rho_b
- uses: p_b u_b rho p a0 gam

```math
\begin{cases} \dfrac{p_b}{\rho_b^{\gamma}} = \dfrac{p_i}{\rho_i^{\gamma}} & u_b > 0 \\[2ex] \dfrac{a_0^2}{\gamma - 1} = \dfrac{a_b^2}{\gamma - 1} + \dfrac{u_b^2}{2} & u_b < 0 \end{cases}
```

### E-E04：喉までの等エントロピー
- defines: rho_t
- uses: p_t p_b rho_b p0_J rho0 gam u_b

```math
\frac{p_t}{\rho_t^{\gamma}} = \begin{cases} p_b/\rho_b^{\gamma} & u_b > 0 \\ p_{0,J}/\rho_0^{\gamma} & u_b < 0 \end{cases}
```

### E-E05：喉のエネルギー
- defines: u_t
- uses: rho_t p_t rho_b p_b u_b a0 gam

```math
\frac{a_t^2}{\gamma - 1} + \frac{u_t^2}{2} = \begin{cases} \dfrac{a_b^2}{\gamma - 1} + \dfrac{u_b^2}{2} & u_b > 0 \\[2ex] \dfrac{a_0^2}{\gamma - 1} & u_b < 0 \end{cases}, \qquad a_t = \sqrt{\gamma p_t/\rho_t}
```

### E-E06：質量
- defines: p_b
- uses: rho_b u_b rho_t u_t psi
- kind: 釣り合い

```math
\rho_b\,\lvert u_b\rvert = \psi\,\rho_t\,u_t
```

### E-E07：喉の条件（亜音速は圧力，チョークは音速）
- defines: p_t
- uses: p0_J p_b u_t rho_t u_b gam

```math
\begin{cases} p_t = p_{0,J} \ (u_b > 0), \quad p_t = p_b \ (u_b < 0) & u_t < a_t \\ u_t = a_t & \text{チョーク} \end{cases}
```

### E-E08：管端の面の流束（エネルギーは，生成 enthalpy を含む絶対の比全 enthalpy で運ぶ．$h(T, Y)$ は熱物性の式（E-H01〜E-H07）と同じ関数．流出は端のセルの組成 $Y_i$ で，静的な状態 $(p_b,\ \rho_b)$ から温度を決める．流入は容器のよどみ状態）
- defines: Fend
- uses: rho_b u_b p_b Y n_rest ek Rk H_J
- kind: 釣り合い

```math
\hat F_{end} = \Big(\rho_b u_b,\ \ \rho_b u_b^2 + p_b,\ \ \rho_b u_b\,H_b,\ \ \rho_b u_b\,Y_k^{\text{風上}}\Big), \qquad H_b = \begin{cases} h(T_b,\ Y_i) + \dfrac{u_b^2}{2}, \quad T_b = \dfrac{p_b}{\rho_b\,R(Y_i)} & u_b > 0 \\[2ex] H_J & u_b \le 0 \end{cases}
```

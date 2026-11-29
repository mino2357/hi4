---
node: スロットルと再循環弁
source: R-30
---

# 式：スロットルの動きと再循環弁

### E-TH01：スロットルの開口の比（時刻 $t_0$ から時間 $t_{th}$ をかけて，$\psi_0$ から $\psi_1$ へ，初めと終わりの速さが $0$ の 3 次式で動かす）
- defines: psi_th
- uses: t_th t_th0 psi_th0 psi_th1

```math
\psi_{th} = \psi_0 + (\psi_1 - \psi_0)\,(3\tau^2 - 2\tau^3), \qquad \tau = \operatorname{clip}\!\left(\frac{t - t_0}{t_{th}},\ 0,\ 1\right)
```

### E-TH02：再循環弁の面積（スロットルの前後の圧力差 $p_2 - p_{st}$ が $\Delta p_o$ を超えると開き，$\Delta p_c$（$\lt \Delta p_o$）を下回ると閉じる．その間は前の状態のまま．初めは閉じている）
- defines: A_rv
- uses: A_rv_max p2 p_st dp_rvo dp_rvc

```math
A_{rv} = \begin{cases} A_{rv,max} & \text{開いている} \\ 0 & \text{閉じている} \end{cases}
```

### E-TH03：再循環弁の流量（コンプレッサの出口側から入口側へ．逆向きは入口側から．$\Psi$ はいつも $r \le 1$ で使う）
- defines: mdot_rv
- uses: A_rv p2 T2 p01 T01 Psi

```math
\dot m_{rv} = \begin{cases} A_{rv}\,\dfrac{p_2}{\sqrt{R T_2}}\,\Psi\!\left(\dfrac{p_{01}}{p_2}\right) & p_2 \ge p_{01} \\[2ex] -A_{rv}\,\dfrac{p_{01}}{\sqrt{R T_{01}}}\,\Psi\!\left(\dfrac{p_2}{p_{01}}\right) & p_2 \lt p_{01} \end{cases}
```

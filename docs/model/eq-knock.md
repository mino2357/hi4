---
node: ノック
source: D-13 R-16
---

# 式：ノックの指標と点火時期

### E-Q01：自着火の遅れ（Douaud と Eyzat 1978．$\tau_{ig}$ は s，$p$ は Pa，$p_{atm} = 101\,325$ Pa，$T_u$ は K．もとの式は圧力が atm，時間が ms）
- defines: tau_ig
- uses: C_ig p_cyl T_u ON

```math
\tau_{ig} = C_{ig} \cdot 17.68\times10^{-3}\left(\frac{\mathrm{ON}}{100}\right)^{3.402}\left(\frac{p}{p_{atm}}\right)^{-1.7}\exp\!\left(\frac{3800}{T_u}\right)
```

### E-Q02：ノックの指標（Livengood–Wu．吸気弁が閉じた時点から，区切りの角度 $\theta_K$ まで積分する．$\theta_K$ は，燃えた割合（E-X04）が $x_K$ に達する角度で，燃焼の終わり $\theta_e$ を超えない．$x_K = 1$（既定）なら $\theta_K = \theta_e$．失火と，遅れて燃えないサイクルは，排気弁の開き）
- defines: I_K
- uses: tau_ig x_K th_s dth_b th_EVO a_W m_W

```math
\frac{dI_K}{dt} = \frac{1}{\tau_{ig}} \quad (\theta_n \le \theta_K), \qquad \theta_K = \min\!\left(\theta_s + \Delta\theta_b\left[\frac{-\ln(1 - x_K)}{a_W}\right]^{1/(m_W + 1)},\ \theta_e\right), \qquad \theta_e = \min\big(\theta_s + \Delta\theta_b,\ \theta_{EVO}\big)
```

### E-Q03：点火時期（MBT と，ノックの限界のうち，遅い方．前のサイクルまでの指標から，サイクルをまたいで決める．ノックとするのは，区切りの角度 $\theta_K$ での指標 $I_K(\theta_K)$ が $1$ 以上のサイクル．$I_K$ は時間について単調に増えるので，これは「$I_K$ が $1$ に達した時点で，まだ燃えていない割合 $1 - x_b$ が $1 - x_K$ 以上残っている」ことと同じ．残りがそれより少なくなってからの自着火は，ノックと数えない）
- defines: th_ign
- uses: I_K x_b x_K

```math
\theta_{ign} = \max\big(\theta_{MBT},\ \theta_{KL}\big), \qquad \theta_{KL}:\ I_K(\theta_K) < 1 \text{ が成り立つ，最も進んだ時期}
```

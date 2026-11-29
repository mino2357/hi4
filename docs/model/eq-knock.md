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

### E-Q02：ノックの指標（Livengood–Wu．吸気弁が閉じた時点から積分する）
- defines: I_K
- uses: tau_ig

```math
\frac{dI_K}{dt} = \frac{1}{\tau_{ig}}
```

### E-Q03：点火時期（MBT と，ノックの限界のうち，遅い方．前のサイクルまでの指標から，サイクルをまたいで決める）
- defines: th_ign
- uses: I_K x_b

```math
\theta_{ign} = \max\big(\theta_{MBT},\ \theta_{KL}\big), \qquad \theta_{KL}:\ I_K < 1 \text{ が燃焼の終わりまで成り立つ，最も進んだ時期}
```

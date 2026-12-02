---
node: 燃料
source: D-18 R-20 R-21 R-24
---

# 式：燃料の制御（噴射量，排気の温度の制限，気筒別の補正）

### E-N01：排気の温度の平均
- defines: T_exbar
- uses: Fend T

```math
\bar T_{ex} = \frac{\oint \dot m\,T\,dt}{\oint \dot m\,dt}
```

### E-N02：目標の当量比（1 サイクルごとに，排気の温度の平均と上限の差に比例して上げ下げする．$k$ はサイクルの番号．初めの値は $\phi_{set}$．排気の温度の平均が「無い」（流れが無い）サイクルは，前の値のまま）
- defines: phi_t
- uses: phi_set phi_max T_exbar T_lim k_Tex

```math
\phi_t^{(k+1)} = \operatorname{clip}\!\left(\phi_t^{(k)} + k_T\,\frac{\bar T_{ex}^{(k)} - T_{lim}}{T_{lim}},\ \phi_{set},\ \phi_{max}\right)
```

### E-N03：噴射量の指令（吸気弁が閉じた時点の筒内の空気から）
- defines: m_ref
- uses: phi_t mY_u AFst

```math
m_{ref,n} = \phi_t\,\frac{m_{a,IVC,n}}{\mathrm{AF}_{st}}
```

### E-N04：噴射量（補正と，噴射弁のばらつき）
- defines: m_cmd
- uses: m_ref c_com c_n g_n

```math
m_{inj,n} = g_n\,m_{ref,n}\,(1 + c_{com} + c_n)
```

### E-N05：共通の補正（1 サイクルごとに，目標と，センサの出力から換算した当量比の 1 サイクルの平均 $\bar\phi_s$ の差を積む．切ると $0$）
- defines: c_com
- uses: phi_s phi_t k_com c_max

```math
c_{com}^{(k+1)} = \operatorname{clip}\!\left(c_{com}^{(k)} + k_c\,\big(\phi_t - \bar\phi_s^{(k)}\big),\ -c_{max},\ c_{max}\right)
```

### E-N06：気筒ごとのずれの推定（センサの出力を，気筒ごとのクランク角の窓で平均し，4 気筒の平均からの差を取る．窓は，その気筒の排気弁が開く角度から $\theta_{del}$ だけ後に始まる，幅 $\pi$ の区間）
- defines: d_n
- uses: phi_s theta Delta_n th_EVO th_del
- variant: 気筒別の補正=入

```math
d_n = \bar\phi_{s,n} - \frac14\sum_{m=1}^{4}\bar\phi_{s,m}, \qquad \bar\phi_{s,n} = \frac{1}{\pi}\int_{\theta_{EVO} + \Delta_n + \theta_{del}}^{\theta_{EVO} + \Delta_n + \theta_{del} + \pi} \phi_s\,d\theta
```

### E-N07：気筒ごとの補正（切）
- defines: c_n
- uses:
- variant: 気筒別の補正=切

```math
c_n = 0
```

### E-N08：気筒ごとの補正（入．1 サイクルごとに，ずれの推定を引いて積み，4 気筒の平均を $0$ に戻し，$\pm c_{max}$ で切る．切った値を次のサイクルの状態にする（積分の状態を切るので，張り付いた間に積み過ぎない）．切ったときは平均が $0$ からずれることがある）
- defines: c_n
- uses: d_n k_cyl c_max
- variant: 気筒別の補正=入

```math
c_n^{(k+1)} = \operatorname{clip}\!\left(\tilde c_n - \frac14\sum_{m=1}^{4}\tilde c_m,\ -c_{max},\ c_{max}\right), \qquad \tilde c_n = c_n^{(k)} - k_{cyl}\,d_n^{(k)}
```

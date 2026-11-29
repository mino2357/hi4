---
node: 損失の分解
source: R-36
---

# 式：仕事で見た損失の分解（筒内だけを切り出して，条件を 1 つずつ理想に戻す）

周期定常の解の，吸気弁が閉じた時点の筒内の状態（気筒ごと）から，排気弁が開くまでを，筒内の式（E-Z01〜E-Z13，燃焼，化学，筒内の壁）で計算し直す．この区間は弁が閉じているので，管と過給機は計算し直さない．理想に戻す順序は固定する：壁への熱 → 燃焼の時期 → 気体の性質．値は順序に依る．効率の分母は，場合 1，2 は燃料の発熱量 $E_f$，差（E-LB06〜E-LB08）は実際に出た熱 $E_f - E_{ub}$．$\sum_n$ は 4 気筒の和，$\theta_{IVC}$，$\theta_{EVO}$ は吸気弁が閉じる角度と排気弁が開く角度．

### E-LB01：実際の解の，閉じた区間の図示仕事（場合 1）
- defines: W_c1
- uses: p_cyl dVdth th_n th_EVO

```math
W_c^{(1)} = \sum_{n=1}^{4} \int_{\theta_{IVC}}^{\theta_{EVO}} p_n\,dV_n
```

### E-LB02：壁への熱を $0$ にした場合（場合 3．$p_n^{(3)}$ は，$\dot Q_w = 0$ として計算し直した筒内圧．燃焼の始まり，期間，燃えた割合は実際の解の値のまま）
- defines: W_c3
- uses: dVdth th_n th_EVO th_s dth_b eta_b

```math
W_c^{(3)} = \sum_{n=1}^{4} \int_{\theta_{IVC}}^{\theta_{EVO}} p_n^{(3)}\,dV_n
```

### E-LB03：上死点での瞬間の燃焼にした場合（場合 4．$\dot Q_w = 0$ のまま，上死点で，実際の解と同じ割合 $\eta_b$ の未燃部を，体積を変えずに既燃部へ移す）
- defines: W_c4
- uses: dVdth th_n th_EVO eta_b

```math
W_c^{(4)} = \sum_{n=1}^{4} \int_{\theta_{IVC}}^{\theta_{EVO}} p_n^{(4)}\,dV_n
```

### E-LB04：組成を凍結し，比熱を一定にした場合（場合 5．組成と $c_v$，$R$ は吸気弁が閉じた時点の値のまま．$\dot Q_w = 0$．上死点で，気筒 $n$ に熱 $\eta_{comb} H_u\,m_{inj,n}$ を，体積を変えずに加える）
- defines: W_c5
- uses: dVdth th_n th_EVO cv Rgas eta_comb LHV m_cmd

```math
W_c^{(5)} = \sum_{n=1}^{4} \int_{\theta_{IVC}}^{\theta_{EVO}} p_n^{(5)}\,dV_n
```

### E-LB05：未燃損失（場合 2．計算し直さず，燃えなかった分も，燃えた分と同じ効率で仕事になったとみなす）
- defines: de_ub
- uses: eta_ig eta_comb

```math
\Delta\eta_{ub} = \eta_{ig}\,(1 - \eta_{comb})
```

### E-LB06：冷却損失
- defines: de_cool
- uses: W_c3 W_c1 E_fuel E_ub

```math
\Delta\eta_{cool} = \frac{W_c^{(3)} - W_c^{(1)}}{E_f - E_{ub}}
```

### E-LB07：時間損失
- defines: de_time
- uses: W_c4 W_c3 E_fuel E_ub

```math
\Delta\eta_{time} = \frac{W_c^{(4)} - W_c^{(3)}}{E_f - E_{ub}}
```

### E-LB08：実在の気体の損失
- defines: de_gas
- uses: W_c5 W_c4 E_fuel E_ub

```math
\Delta\eta_{gas} = \frac{W_c^{(5)} - W_c^{(4)}}{E_f - E_{ub}}
```

### E-LB09：理論サイクルの効率（$\gamma_{IVC}$ は，吸気弁が閉じた時点の筒内の比熱比の，4 気筒の平均）
- defines: eta_otto
- uses: eps_c gam

```math
\eta_{otto} = 1 - \varepsilon^{\,1 - \gamma_{IVC}}
```

### E-LB10：残り（理論サイクルの効率と，場合 5 の効率の差）
- defines: de_rest
- uses: eta_otto eta_comb eta_ig de_ub de_cool de_time de_gas

```math
\eta_{otto} = \eta_{comb}\,\eta_{ig} + \Delta\eta_{ub} + \Delta\eta_{cool} + \Delta\eta_{time} + \Delta\eta_{gas} + \Delta\eta_{rest}
```

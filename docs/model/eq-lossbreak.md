---
node: 損失の分解
source: R-36
---

# 式：仕事で見た損失の分解（筒内だけを切り出して，条件を 1 つずつ理想に戻す）

比で定義する指標は，分母が $0$ のとき（燃料を止めた，全部の気筒が失火した，回転が止まった）は値を出さず「無い」と記録する（$0$ や有限でない値を入れない）．

周期定常の解の，吸気弁が閉じた時点の筒内の状態（気筒ごと）から，排気弁が開くまでを，筒内の式（E-Z01〜E-Z13，燃焼，化学，筒内の壁）で計算し直す．この区間は弁が閉じているので，管と過給機は計算し直さない．理想に戻す順序は固定する：壁への熱 → 燃焼の時期 → 気体の性質．値は順序に依る．差（E-LB06〜E-LB08，E-LB12）の分母は，どれも燃料の発熱量 $E_f$．$E_{rel}$ は，閉じた区間に筒内で実際に出た化学エネルギー（E-LB11）．開いた区間（下死点から吸気弁が閉じるまでと，排気弁が開いてから下死点まで）の図示仕事は，閉じた区間の外の仕事として別に示す（E-LB12）．$\sum_n$ は 4 気筒の和，$\theta_{IVC}$，$\theta_{EVO}$ は吸気弁が閉じる角度と排気弁が開く角度．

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

### E-LB04：組成を凍結し，比熱を一定にした場合（場合 5．組成と $c_v$，$R$ は吸気弁が閉じた時点の値のまま．$\dot Q_w = 0$．上死点で，気筒 $n$ に，実際に出た化学エネルギー $E_{rel,n}$ を，体積を変えずに加える）
- defines: W_c5
- uses: dVdth th_n th_EVO cv Rgas E_rel

```math
W_c^{(5)} = \sum_{n=1}^{4} \int_{\theta_{IVC}}^{\theta_{EVO}} p_n^{(5)}\,dV_n
```

### E-LB05：未燃損失（燃え残った分も，場合 5 と同じ効率で仕事になったとみなす）
- defines: de_ub
- uses: W_c5 E_rel E_fuel

```math
\Delta\eta_{ub} = \frac{W_c^{(5)}}{E_{rel}} - \frac{W_c^{(5)}}{E_f}
```

### E-LB06：冷却損失
- defines: de_cool
- uses: W_c3 W_c1 E_fuel

```math
\Delta\eta_{cool} = \frac{W_c^{(3)} - W_c^{(1)}}{E_f}
```

### E-LB07：時間損失
- defines: de_time
- uses: W_c4 W_c3 E_fuel

```math
\Delta\eta_{time} = \frac{W_c^{(4)} - W_c^{(3)}}{E_f}
```

### E-LB08：実在の気体の損失
- defines: de_gas
- uses: W_c5 W_c4 E_fuel

```math
\Delta\eta_{gas} = \frac{W_c^{(5)} - W_c^{(4)}}{E_f}
```

### E-LB09：理論サイクルの効率（$\gamma_{IVC}$ は，吸気弁が閉じた時点の筒内の比熱比の，4 気筒の平均）
- defines: eta_otto
- uses: eps_c gam

```math
\eta_{otto} = 1 - \varepsilon^{\,1 - \gamma_{IVC}}
```

### E-LB10：残り（理論サイクルの効率と，場合 5 で出た熱あたりの効率 $W_c^{(5)}/E_{rel}$ の差．弁が下死点で開閉し，断熱，瞬間の燃焼，比熱が一定，完全燃焼の極限で，すべての差とともに $0$．弁の時期による損失（閉じた区間が下死点から下死点より短い分）は，この残りに入る）
- defines: de_rest
- role: 出力
- uses: eta_otto eta_comb eta_ig de_open de_ub de_cool de_time de_gas

```math
\eta_{otto} = \eta_{comb}\,\eta_{ig} - \Delta\eta_{open} + \Delta\eta_{cool} + \Delta\eta_{time} + \Delta\eta_{gas} + \Delta\eta_{ub} + \Delta\eta_{rest}
```

### E-LB11：閉じた区間に筒内で出た化学エネルギー（気筒ごとの，吸気弁が閉じた時点と排気弁が開いた時点の化学エネルギーの差に，その間に噴射した燃料を足す．$E_{ch}$ は気体と液体の燃料の化学エネルギーで，未燃損失（E-A19）と同じ低位発熱量の基準）
- defines: E_rel
- uses: m_u m_b mY_u mY_b n_rest_u n_rest_b LHV_k LHV m_fl mdot_inj

```math
E_{rel} = \sum_{n=1}^{4}\left[E_{ch,n}(\theta_{IVC}) - E_{ch,n}(\theta_{EVO}) + H_u\int_{\theta_{IVC}}^{\theta_{EVO}} \dot m_{inj,n}\,dt\right], \qquad E_{ch} = \sum_{z = u,\,b} m_z\Big(Y_{f,z} H_{u,f} + (1 - Y_{f,z})\sum_i w_{i,z} H_{u,i}\Big) + H_u\,m_{f,l}
```

### E-LB12：閉じた区間の外の仕事（圧縮行程と膨張行程の図示仕事のうち，閉じた区間の外で出た分．損失ではなく仕事で，正なら得）
- defines: de_open
- uses: W_ind W_pump W_c1 E_fuel

```math
\Delta\eta_{open} = \frac{W_i - W_p - W_c^{(1)}}{E_f}
```

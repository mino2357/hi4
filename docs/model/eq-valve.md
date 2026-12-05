---
node: 弁
source: D-10 R-11
---

# 式：弁の揚程と開口面積

### E-L01：揚程（形 $\lambda$ は，開き始めと閉じ終わりで 2 階微分まで $0$ の多項式．$0 \le \xi \le 1$ の外では $0$）
- defines: L_v
- uses: th_n th_o phi_cam dth_v L_max

```math
L_v = L_{max}\,\lambda(\xi), \qquad \lambda(\xi) = 64\,\xi^3(1 - \xi)^3, \qquad \xi = \frac{\theta_n - \theta_o - \varphi}{\Delta\theta_v}
```

### E-L02：幾何学的な開口面積（同じ動きの弁をまとめる）
- defines: Av_v
- uses: L_v d_v n_v

```math
A_v = n_v\,\min\!\left(\pi d_v L_v,\ \frac{\pi}{4} d_v^2\right)
```

### E-L03：弁の流量係数（管端の式 E-E01 の $C_d$ に，弁ではこの値を入れる．揚程と径の比の 1 次式．比は，開口面積（E-L02）がポートの面積で頭打ちになる $1/4$ で止める．こうすると，有効な開口面積 $C_d A_v$ は，$C_{d,0} \ge \alpha/2$ のとき揚程について減らない．$\alpha = 0$（既定）なら，揚程によらず $C_{d,0}$）
- defines: Cd_v
- role: 手順
- uses: Cd0_v alpha_cd Cd_min Cd_max L_v d_v

```math
C_d = \operatorname{clip}\!\left(C_{d,0} - \alpha\,\min\!\left(\frac{L_v}{d_v},\ \frac14\right),\ C_{d,min},\ C_{d,max}\right)
```


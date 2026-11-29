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

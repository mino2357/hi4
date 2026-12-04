---
node: 管端
source: R-37
---

# 式：管の出口の音の放射（並列の抵抗と慣性）

大気に開いた管端（開口の比 1）で，放射のインピーダンスを，並列の抵抗 $\kappa\rho_0 c_0$ と慣性 $\delta\rho_0 a$ で近似する．$u_b$ は管端の流速（端へ向かう向き，つまり外へ出る向きが正．E-E02），$a = \sqrt{A/\pi}$ は管端の半径，$\rho_0$，$c_0$ は大気の密度と音速．低い周波数で，端の補正が $\delta a$，放射の抵抗が $\rho_0 c_0 (ka)^2\delta^2/\kappa$ になる．$\delta = 0.6133$，$\kappa = 4\delta^2$ で，フランジの無い円管の厳密な解（Levine と Schwinger）の低い周波数の値（端の補正 $0.6133\,a$，反射率の大きさ $1 - (ka)^2/2$）に一致する．数値と，厳密な解の当てはめ（Silva ほか 2009）との比べは `docs/figures/radiation-end.html`．

### E-RD01：放射の圧力（並列の抵抗を通る分）
- defines: p_rad
- uses: kappa_r rho_amb c_amb u_b w_rad
- variant: 開いた端=放射

```math
p_{rad} = \kappa\,\rho_0 c_0\,(u_b - w)
```

### E-RD02：慣性を通る分の流速（定常の流れでは $w = u_b$ になり，$p_{rad} = 0$）
- defines: w_rad
- uses: delta_r rho_amb A p_rad
- kind: 釣り合い
- variant: 開いた端=放射

```math
\delta\,\rho_0 a\,\frac{dw}{dt} = p_{rad}, \qquad a = \sqrt{A/\pi}
```

### E-RD03：管端が見る外の圧力（管端の式 E-E04〜E-E07 の容器のよどみ圧 $p_{0,J}$ を，この値と読む）
- defines: p_ext
- role: 手順
- uses: p_amb p_rad
- variant: 開いた端=放射

```math
p_{ext} = p_{atm} + p_{rad}
```

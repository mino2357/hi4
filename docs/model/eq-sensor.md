---
node: センサ
source: R-23
---

# 式：A/F センサ（限界電流式）

### E-AF01：定常のポンプ電流（拡散層を通る各種の流束から．$x_i$ はセンサの位置の気体のモル分率，$\tilde D_i$ は拡散係数の $\mathrm{O_2}$ に対する比（$\tilde D_{\mathrm{O_2}} = 1$），$f_p$ は圧力による変化）
- defines: Ip_ss
- uses: Y n_rest p D_i G_af k_ps p_ref

```math
I_{p,ss} = G_{AF}\,f_p \sum_i \nu_i\,\tilde D_i\,x_i, \qquad \nu_{\mathrm{O_2}} = 1, \quad \nu_{\mathrm{CO}} = \nu_{\mathrm{H_2}} = -\tfrac12, \qquad f_p = \frac{p\,(k_p + p_{ref})}{p_{ref}\,(k_p + p)}
```

### E-AF02：応答（検出室と保護カバーの中の気体の入れ替わり）
- defines: Ip
- uses: Ip_ss tau_s

```math
\frac{dI_p}{dt} = \frac{I_{p,ss} - I_p}{\tau_s}
```

### E-AF03：出力から換算した当量比（基準の組成の気体で，圧力が $p_{ref}$ のとき，気体の当量比に一致するように定める．基準の組成 $x_i^{ref}(\phi)$：$\phi \le 1$ は完全燃焼で $x_{\mathrm{O_2}} = a(1 - \phi)/(\phi\,y/4 + 4.76\,a)$，$a = 1 + y/4$（空気は $\mathrm{O_2} : \mathrm{N_2} = 1 : 3.76$．熱の性質の空気と同じ）．$\phi \gt 1$ は $\mathrm{O_2}$ が $0$ で，CO と $\mathrm{H_2}$ は C，H，O の収支と $x_{\mathrm{H_2O}}\,x_{\mathrm{CO}}/(x_{\mathrm{CO_2}}\,x_{\mathrm{H_2}}) = K_{ref}$ から決まる）
- defines: phi_s
- uses: Ip G_af D_i K_ref y_HC

```math
G_{AF} \sum_i \nu_i\,\tilde D_i\,x_i^{ref}(\phi_s) = I_p
```

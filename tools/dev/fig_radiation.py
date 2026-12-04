#!/usr/bin/env python3
"""P-69（管の出口の音の放射）の式の案の数値と図．docs/figures/radiation-end.html を書く．

比べる相手：Silva, Guillemain, Kergomard, Mallaroni, Norris (2009), J. Sound Vib. 322, 255-263 の式 (21)(22)
（フランジの無い端．ka < 3 で誤差 2 % 未満）と，同じ論文の因果的な Padé の形（式 (16)．ka <= 2 で誤差 8 % 未満）．
"""
import cmath, math, sys

ETA = 0.6133
def ref_R(x):   # 式 (21)
    a1, a2, a3, beta = 0.800, 0.266, 0.0263, 0.5
    return (1 + a1*x*x) / (1 + (beta + a1)*x*x + a2*x**4 + a3*x**6)
def ref_L(x):   # 式 (22)
    b1, b2, b3, b4 = 0.0599, 0.238, -0.0153, 0.00150
    return ETA * (1 + b1*x*x) / (1 + b2*x*x + b3*x**4 + b4*x**6)
def rl(x, kappa, delta=ETA):
    """並列の抵抗 κρc と慣性 δρa（時間の因子 exp(+jωt)）．|R| と端の補正 L/a．"""
    if x == 0: return 1.0, delta
    z = kappa * 1j*delta*x / (kappa + 1j*delta*x)
    r = (z - 1) / (z + 1)
    return abs(r), -cmath.phase(-r) / (2*x)
def pade(x):
    """Silva ほかの Padé の形（時間の因子 exp(−jωt)）．"""
    n1, d1, d2 = 0.167, 1.393, 0.457
    if x == 0: return 1.0, (d1 - n1) / 2
    j = 1j*x
    r = -(1 - n1*j) / (1 - d1*j + d2*j*j)
    return abs(r), cmath.phase(-r) / (2*x)

K4 = 4*ETA*ETA
xs = [i*0.02 for i in range(0, 151)]
series = {
    'ref': [(x, ref_R(x), ref_L(x)) for x in xs],
    'rl4': [(x, *rl(x, K4)) for x in xs],
    'rl1': [(x, *rl(x, 1.0)) for x in xs],
    'pade': [(x, *pade(x)) for x in xs],
}

def chart(idx, ymin, ymax, yticks, ylabel, extra=None):
    W, H, L, R, T, B = 720, 330, 56, 150, 16, 44
    sx = lambda x: L + (W - L - R) * x / 3.0
    sy = lambda y: T + (H - T - B) * (ymax - y) / (ymax - ymin)
    o = [f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="{ylabel}">']
    for yt in yticks:
        o.append(f'<line x1="{L}" x2="{W-R}" y1="{sy(yt):.1f}" y2="{sy(yt):.1f}" stroke="var(--grid)"/>')
        o.append(f'<text x="{L-8}" y="{sy(yt)+4:.1f}" text-anchor="end" font-size="12" fill="var(--mute)">{yt:g}</text>')
    for xt in [0, 0.5, 1, 1.5, 2, 2.5, 3]:
        o.append(f'<line x1="{sx(xt):.1f}" x2="{sx(xt):.1f}" y1="{H-B}" y2="{H-B+5}" stroke="var(--axis)"/>')
        o.append(f'<text x="{sx(xt):.1f}" y="{H-B+20}" text-anchor="middle" font-size="12" fill="var(--mute)">{xt:g}</text>')
    o.append(f'<line x1="{L}" x2="{W-R}" y1="{H-B}" y2="{H-B}" stroke="var(--axis)"/>')
    o.append(f'<text x="{(L+W-R)/2:.0f}" y="{H-6}" text-anchor="middle" font-size="12" fill="var(--mute)">ka（波数 × 管端の半径）</text>')
    names = [('ref', 'var(--fg)', '厳密な解の当てはめ', ''), ('rl4', 'var(--s1)', '案：κ = 4δ²', ''), ('rl1', 'var(--s2)', 'κ = 1', '6 4'), ('pade', 'var(--s3)', 'Padé（状態 2 つ）', '2 3')]
    ends = []
    for key, col, name, dash in names:
        pts = ' '.join(f'{sx(p[0]):.1f},{sy(min(max(p[idx], ymin), ymax)):.1f}' for p in series[key])
        d = f' stroke-dasharray="{dash}"' if dash else ''
        o.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="2"{d}/>')
        ends.append([sy(min(max(series[key][-1][idx], ymin), ymax)), col, name])
    if extra is not None:
        o.append(f'<line x1="{L}" x2="{W-R}" y1="{sy(extra[0]):.1f}" y2="{sy(extra[0]):.1f}" stroke="var(--crit)" stroke-width="2" stroke-dasharray="1 4"/>')
        ends.append([sy(extra[0]), 'var(--crit)', extra[1]])
    ends.sort()
    for i in range(1, len(ends)):   # 右端の名前が重ならないように
        if ends[i][0] - ends[i-1][0] < 15: ends[i][0] = ends[i-1][0] + 15
    for y, col, name in ends:
        o.append(f'<text x="{W-R+8}" y="{y+4:.1f}" font-size="12" fill="{col}">{name}</text>')
    o.append('</svg>')
    return ''.join(o)

rows = ''
for x in [0.1, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0]:
    a, b, c, d = (ref_R(x), ref_L(x)), rl(x, K4), rl(x, 1.0), pade(x)
    rows += f'<tr><td>{x:g}</td><td>{a[0]:.3f}</td><td>{b[0]:.3f}</td><td>{c[0]:.3f}</td><td>{d[0]:.3f}</td><td>{a[1]:.3f}</td><td>{b[1]:.3f}</td><td>{c[1]:.3f}</td><td>{d[1]:.3f}</td></tr>'
c0, rows2 = 347.0, ''
for name, dia in [('尾管（径 45 mm）', 0.045), ('排気管（径 50 mm）', 0.050), ('吸気管（径 60 mm）', 0.060)]:
    a = dia/2
    rows2 += f'<tr><td>{name}</td><td>{c0/(2*math.pi*a):.0f} Hz</td><td>{ETA*a*1e3:.1f} mm</td><td>{ETA*a/(K4*c0)*1e6:.1f} µs</td></tr>'
err = lambda f, lim: max(abs(f(x)[0] - ref_R(x)) / ref_R(x) for x in xs if 0 < x <= lim)
errL = lambda f, lim: max(abs(f(x)[1] - ref_L(x)) / ref_L(x) for x in xs if 0 < x <= lim)
f4, f1 = (lambda x: rl(x, K4)), (lambda x: rl(x, 1.0))

html = f'''<title>管の出口の音の放射の式の数値</title>
<meta name="claude:viewport-fit-sides" content="cover">
<style>
/* 1 段組の読み物．図は幅いっぱい，図ごとに「何が見えるか」を先に書く */
:root{{--bg:#f9f9f9;--surf:#ffffff;--fg:#191919;--mute:#666666;--grid:#e7e7e7;--axis:#c2c2c2;--soft:#eef1f4;--accent:#1757ac;
  --s1:#257de0;--s2:#f47230;--s3:#00b894;--crit:#dc3c3d;
  --body:"Hiragino Sans","Noto Sans JP","Yu Gothic UI",system-ui,sans-serif}}
@media (prefers-color-scheme:dark){{:root:not([data-theme="light"]){{--bg:#0b0b0b;--surf:#191919;--fg:#efefef;--mute:#9c9c9c;--grid:#303030;--axis:#474747;--soft:#20252b;--accent:#84b9f3;
  --s1:#338ced;--s2:#e76624;--s3:#00a888;--crit:#eb6263;color-scheme:dark}}}}
:root[data-theme="dark"]{{--bg:#0b0b0b;--surf:#191919;--fg:#efefef;--mute:#9c9c9c;--grid:#303030;--axis:#474747;--soft:#20252b;--accent:#84b9f3;
  --s1:#338ced;--s2:#e76624;--s3:#00a888;--crit:#eb6263;color-scheme:dark}}
body{{background:var(--bg);color:var(--fg);font-family:var(--body);font-size:16px;line-height:1.8;
  padding-left:max(16px,env(safe-area-inset-left,0px));padding-right:max(16px,env(safe-area-inset-right,0px));padding-block:28px 56px}}
main{{max-width:46rem;margin:0 auto;display:flex;flex-direction:column;gap:14px}}
h1{{font-size:1.55rem;line-height:1.35;margin:0;text-wrap:balance}}
h2{{font-size:1.15rem;line-height:1.5;margin:22px 0 0;padding-top:18px;border-top:1px solid var(--axis);text-wrap:balance}}
p,ul{{margin:0}}ul{{padding-left:1.4em;display:flex;flex-direction:column;gap:4px}}
.lead,.note{{color:var(--mute)}}.note{{font-size:.9rem}}
.fig{{background:var(--surf);border:1px solid var(--grid);border-radius:6px;padding:12px 10px 8px}}
.fig svg{{display:block;width:100%;height:auto;font-family:var(--body)}}
.eq{{overflow-x:auto;padding:4px 0}}
.tw{{overflow-x:auto}}
table{{border-collapse:collapse;width:100%;min-width:34rem;font-size:.88rem;font-variant-numeric:tabular-nums}}
th,td{{text-align:right;padding:6px 10px;border-bottom:1px solid var(--grid)}}th{{background:var(--soft);font-weight:600}}
th:first-child,td:first-child{{text-align:left}}
.q{{background:var(--soft);border-left:3px solid var(--accent);padding:14px 16px}}
mjx-container{{color:var(--fg)}}
</style>
<script>window.MathJax={{tex:{{inlineMath:[['\\\\(','\\\\)']],displayMath:[['\\\\[','\\\\]']]}},svg:{{fontCache:'global'}}}};</script>
<script src="https://cdnjs.cloudflare.com/ajax/libs/mathjax/3.2.2/es5/tex-svg.js"></script>
<main>
<h1>管の出口の音の放射の式を数値にするとどう見えるか</h1>
<p class="lead">現象 P-69（採用）の式の案．フランジの無い円管の開いた端．横軸はどれも \\(ka\\)（波数 × 管端の半径）．比べる相手は，厳密な解（Levine と Schwinger）の当てはめ式（Silva ほか 2009．\\(ka \\lt 3\\) で誤差 2 % 未満）．</p>

<h2>式の案：並列の抵抗と慣性（状態 1 つ）</h2>
<p>管端が見る外の圧力を，大気の圧力に放射の圧力 \\(p_{{rad}}\\) を足したものにする．\\(u_b\\) は管端から外へ出る向きの流速，\\(w\\) は状態，\\(a\\) は管端の半径，\\(\\rho_0\\)，\\(c_0\\) は大気の密度と音速．</p>
<div class="eq">\\[p_{{rad}} = \\kappa\\,\\rho_0 c_0\\,(u_b - w), \\qquad \\delta\\,\\rho_0 a\\,\\frac{{dw}}{{dt}} = p_{{rad}}\\]</div>
<ul>
<li>定常の流れでは \\(w = u_b\\) になり，\\(p_{{rad}} = 0\\)．今の開いた端と同じになる．</li>
<li>管端が外へした仕事は，\\(w\\) の運動エネルギーの変化と \\(p_{{rad}}^2/(\\kappa\\rho_0 c_0)\\)（外へ出ていく音）の和．エネルギーを生まない．</li>
<li>低い周波数で，端の補正が \\(\\delta a\\)，放射の抵抗が \\(\\rho_0 c_0 (ka)^2\\delta^2/\\kappa\\)．\\(\\delta = 0.6133\\)，\\(\\kappa = 4\\delta^2 = {K4:.4f}\\) と置くと，厳密な解の低い周波数の値（端の補正 \\(0.6133\\,a\\)，\\(\\lvert R\\rvert \\approx 1 - (ka)^2/2\\)）に一致する．</li>
</ul>

<h2>1. 反射率の大きさ：今の端は全部反射する．案は \\(ka \\le 1\\) で厳密な解に 3 % 以内</h2>
<p>黒が厳密な解の当てはめ，青が案（\\(\\kappa = 4\\delta^2\\)），橙の破線が \\(\\kappa = 1\\)（高い周波数で無反射になる置き方），緑の点線が同じ論文の Padé の形（状態 2 つ）．赤の点線が今の開いた端（反射率 1）．</p>
<div class="fig">{chart(1, 0, 1.05, [0, 0.2, 0.4, 0.6, 0.8, 1.0], '反射率の大きさ', (1.0, '今の端（全部反射）'))}</div>
<ul>
<li>案（\\(\\kappa = 4\\delta^2\\)）の差は，\\(ka \\le 1\\) で最大 {err(f4,1.0)*100:.1f} %，\\(ka \\le 2\\) で最大 {err(f4,2.0)*100:.0f} %．高い周波数では反射が残りすぎる（\\(ka = 3\\) で {rl(3.0,K4)[0]:.2f}．厳密な解は {ref_R(3.0):.2f}）．</li>
<li>\\(\\kappa = 1\\) は，\\(ka \\le 1\\) で最大 {err(f1,1.0)*100:.0f} % 低い（低い周波数で音が出すぎる）．</li>
<li>Padé の形は \\(ka \\le 2\\) で最大 {max(abs(pade(x)[0]-ref_R(x))/ref_R(x) for x in xs if 0<x<=2)*100:.0f} % だが，状態が 2 つ要る．</li>
</ul>

<h2>2. 端の補正：管の実効の長さが半径の 0.6 倍ほど伸びる</h2>
<p>端の補正 \\(L/a\\)（反射の位相から決まる，管が外へ伸びて見える長さ）．今の端は 0．</p>
<div class="fig">{chart(2, 0, 0.8, [0, 0.2, 0.4, 0.6, 0.8], '端の補正 L/a', (0.0, '今の端（0）'))}</div>
<ul>
<li>案の差は，\\(ka \\le 1\\) で最大 {errL(f4,1.0)*100:.0f} %，\\(ka \\le 2\\) で最大 {errL(f4,2.0)*100:.0f} %．</li>
</ul>

<h2>数値</h2>
<div class="tw"><table>
<tr><th rowspan="2">ka</th><th colspan="4">反射率の大きさ</th><th colspan="4">端の補正 L/a</th></tr>
<tr><th>厳密</th><th>案</th><th>κ = 1</th><th>Padé</th><th>厳密</th><th>案</th><th>κ = 1</th><th>Padé</th></tr>
{rows}
</table></div>

<h2>この機関の管では，どの周波数に当たるか</h2>
<div class="tw"><table>
<tr><th>管端</th><th>ka = 1 になる周波数</th><th>端の補正 δa</th><th>状態の時定数 δa/(κc₀)</th></tr>
{rows2}
</table></div>
<ul>
<li>大気の音速 347 m/s（300 K）．計算の格子（20 mm）で解ける周波数（3 kHz 付近まで）は，ほぼ \\(ka \\le 1.3\\) に入る．</li>
<li>状態の時定数は，管の計算の刻み（15 µs の大きさ）と同じ大きさ．陽な時間積分の安定の範囲には入るが，仕様で解き方を決める．</li>
</ul>

<h2>割り切り</h2>
<ul>
<li>平均の流れ（排気の噴流）が放射に与える影響は入れない．</li>
<li>管端は，フランジの無い薄い円管とみなす（車体や地面は入れない）．</li>
<li>聞く位置の音圧の式（管端の質量流量の変化の点音源．E-SN01）は変えない．低い周波数では，管端が外へした仕事の平均が，点音源の音のパワーと一致する．</li>
</ul>
<p class="note">出典：F. Silva, Ph. Guillemain, J. Kergomard, B. Mallaroni, A. N. Norris, “Approximation formulae for the acoustic radiation impedance of a cylindrical pipe”, J. Sound Vib. 322 (2009) 255–263（arXiv:0811.3625）．式 (21)，(22) と表 1 のフランジの無い端の係数，式 (16) の Padé の形の係数を使った．</p>
</main>
'''
open(sys.argv[1] if len(sys.argv) > 1 else 'docs/figures/radiation-end.html', 'w', encoding='utf-8').write(html)
print('K4', K4, 'err|R| ka<=1', err(f4, 1.0), 'ka<=2', err(f4, 2.0), 'errL', errL(f4, 1.0), errL(f4, 2.0), 'k1', err(f1, 1.0))
print('R at ka=1: ref', ref_R(1.0), 'rl4', rl(1.0, K4), 'rl1', rl(1.0, 1.0), 'pade', pade(1.0))

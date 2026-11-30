# K-57（膨張室の透過損失）の結果の図 docs/figures/k57-expansion-chamber.svg を書く（値は docs/changes/2026-11-30-impl-stage2c.md の表）．使い方： python3 tools/dev/fig_k57.py 出力.svg
import math, sys
W = 760
FONT = '"Hiragino Sans","Noto Sans CJK JP","Noto Sans JP","Yu Gothic",system-ui,sans-serif'
C1, C2, C3 = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e6e6e6", "#b3b3b3"
out = []
def t(x, y, s, size=13, fill=INK, anchor="start", weight="normal"):
    out.append(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" text-anchor="{anchor}" font-weight="{weight}">{s}</text>')

def panel(y0, title, sub, xs, ys, xlab, ylab, xticks, yticks, series, refs=(), logx=False, logy=False, h=250, annotate=()):
    L, R, T, B = 78, 210, 56, 44
    pw, ph = W - L - R, h
    t(24, y0 + 22, title, 16, INK, weight="bold")
    t(24, y0 + 42, sub, 12.5, INK2)
    ox, oy = L, y0 + T
    fx = (lambda v: math.log10(v)) if logx else (lambda v: v)
    fy = (lambda v: math.log10(v)) if logy else (lambda v: v)
    x0, x1 = fx(xs[0]), fx(xs[1]); y0_, y1_ = fy(ys[0]), fy(ys[1])
    X = lambda v: ox + (fx(v) - x0) / (x1 - x0) * pw
    Y = lambda v: oy + ph - (fy(v) - y0_) / (y1_ - y0_) * ph
    for v, lab in yticks:
        out.append(f'<line x1="{ox}" x2="{ox+pw}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" stroke="{GRID}" stroke-width="1"/>')
        t(ox - 8, Y(v) + 4, lab, 11.5, INK2, "end")
    for v, lab in xticks:
        t(X(v), oy + ph + 18, lab, 11.5, INK2, "middle")
    out.append(f'<line x1="{ox}" x2="{ox+pw}" y1="{oy+ph}" y2="{oy+ph}" stroke="{AXIS}" stroke-width="1"/>')
    t(ox + pw / 2, oy + ph + 38, xlab, 12, INK2, "middle")
    out.append(f'<text transform="translate({ox-58},{oy+ph/2}) rotate(-90)" font-size="12" fill="{INK2}" text-anchor="middle">{ylab}</text>')
    for (v, lab, dash) in refs:
        out.append(f'<line x1="{ox}" x2="{ox+pw}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" stroke="{INK2}" stroke-width="1.5" stroke-dasharray="{dash}"/>')
        t(ox + 6, Y(v) - 6, lab, 12, INK2)
    for s in series:
        pts = [(X(a), Y(b)) for a, b in s["pts"]]
        if s.get("line", True) and len(pts) > 1:
            d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
            out.append(f'<path d="{d}" fill="none" stroke="{s["c"]}" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"{" stroke-dasharray=\"6 4\"" if s.get("dash") else ""}/>')
        for (x, y) in (pts if s.get("markers", True) else []):
            if s.get("hollow"):
                out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5" fill="#ffffff" stroke="{s["c"]}" stroke-width="2"/>')
            else:
                out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5" fill="{s["c"]}" stroke="#ffffff" stroke-width="2"/>')
        if s.get("label"):
            lx, ly = pts[-1]
            dy = s.get("ldy", 4)
            t(lx + 12, ly + dy, s["label"], 12.5, INK)
    for (a, b, s_, anchor, dx, dy) in annotate:
        t(X(a) + dx, Y(b) + dy, s_, 12, INK, anchor)
    return y0 + T + ph + B + 26

y = 20
# A：管の中の段
y = panel(y, "A．管の中の 1 セルの段は，格子を細かくしても式に近づかない",
          "断面積の比 4 の段 1 つを通るパルスの透過（反射は −0.355，式 −0.600）",
          (170, 950), (0.30, 0.42), "格子のセルの数（管の長さ 2 m）", "透過の比",
          [(200, "200"), (400, "400"), (800, "800")], [(0.30, "0.30"), (0.34, "0.34"), (0.38, "0.38"), (0.42, "0.42")],
          [dict(pts=[(200, 0.32747), (400, 0.33552), (800, 0.33788)], c=C1, label="1 セルの段"),
           dict(pts=[(200, 0.35816), (400, 0.38422), (800, 0.39574)], c=C2, label="長さ 2 cm のなめらかな変化", ldy=20)],
          refs=[(0.40, "式 0.400", "5 4")], logx=True)
# B：透過の比の曲線
xs = [i / 200 for i in range(0, 211)]
m = 4.0
tau = lambda k: 1 / math.sqrt(1 + 0.25 * (m - 1 / m) ** 2 * math.sin(k * math.pi) ** 2)
y = panel(y, "B．膨張室の透過の比（合流部でつなぐ形）",
          "線は式（断面積の比 4），点は計算．kL_c = π（共鳴）の近くだけ式より 0.5〜0.8 % 低い",
          (0, 1.05), (0.4, 1.02), "kL_c / π", "透過の比",
          [(0, "0"), (0.25, "0.25"), (0.5, "0.5"), (0.75, "0.75"), (1.0, "1")], [(0.4, "0.4"), (0.6, "0.6"), (0.8, "0.8"), (1.0, "1.0")],
          [dict(pts=[(x, tau(x)) for x in xs], c=AXIS, label=None, markers=False),
           dict(pts=[(0.25, 0.602208), (0.5, 0.470602), (1.0, 0.992325)], c=C1, line=False, label=None),
           dict(pts=[(0.97, 0.979805), (1.03, 0.979387)], c=C3, line=False, hollow=True, label=None)],
          annotate=[(0.25, 0.602208, "256 セル（π/4，π/2，π）", "start", 10, 22), (0.97, 0.979805, "128 セル（0.97π，1.03π）", "end", -10, 22),
                    (0.5, tau(0.5), "", "start", 0, 0)])
# C：誤差と格子
y = panel(y, "C．誤差と格子：π/4，π/2 は次数 3 以上で 0 へ，π は止まる",
          "合流部でつなぐ形の誤差｜計算 − 式｜．破線は容積でつなぐ形（π）",
          (55, 300), (8e-6, 0.15), "波長あたりのセルの数", "誤差（対数）",
          [(64, "64"), (128, "128"), (256, "256")], [(1e-5, "1e-5"), (1e-4, "1e-4"), (1e-3, "1e-3"), (1e-2, "1e-2"), (1e-1, "1e-1")],
          [dict(pts=[(64, 2.892e-3), (128, 3.623e-4), (256, 3.978e-5)], c=C1, label="kL_c = π/4"),
           dict(pts=[(64, 1.945e-3), (128, 2.322e-4), (256, 1.334e-5)], c=C2, label="kL_c = π/2", ldy=8),
           dict(pts=[(64, 1.598e-3), (128, 6.945e-3), (256, 7.675e-3)], c=C3, label="kL_c = π"),
           dict(pts=[(64, 7.738e-2), (128, 2.705e-2)], c=C3, dash=True, hollow=True, label="kL_c = π（容積の形）")],
          logx=True, logy=True)
H = y
svg = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family=\'{FONT}\'><rect width="{W}" height="{H}" fill="#ffffff"/>' + "".join(out) + "</svg>"
open(sys.argv[1], "w").write(svg)
print(H)

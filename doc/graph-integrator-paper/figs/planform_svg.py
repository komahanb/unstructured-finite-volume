"""Inline SVG of blade planforms, top view, each strip's chord to scale about the pitch axis, stacked; hover on
each strip gives its radius and chord. Input: a JSON list of {"label", "cls", "chord": [32 m]} and the output."""
import json, sys
specs = json.load(open(sys.argv[1])); root, tip = 0.44, 2.0
W, L, Rm, row = 760, 150, 16, 74; sx = (W - L - Rm) / (tip - root); sy = 260.0
H = 30 + row * len(specs) + 26
out = [f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="Blade planforms, top view, chord to scale" style="width:100%;height:auto">']
for i, s in enumerate(specs):
    c = s['chord']; n = len(c); cy = 30 + row * i + row / 2; dr = (tip - root) / n
    top = ' '.join(f"{L + sx * k * dr:.1f},{cy - sy * c[k] / 2:.1f} {L + sx * (k + 1) * dr:.1f},{cy - sy * c[k] / 2:.1f}" for k in range(n))
    bot = ' '.join(f"{L + sx * (k + 1) * dr:.1f},{cy + sy * c[k] / 2:.1f} {L + sx * k * dr:.1f},{cy + sy * c[k] / 2:.1f}" for k in reversed(range(n)))
    out.append(f'<polygon points="{top} {bot}" class="{s["cls"]}"/>')
    if 'overlay' in s:
        o = s['overlay']
        otop = ' '.join(f"{L + sx * k * dr:.1f},{cy - sy * o[k] / 2:.1f} {L + sx * (k + 1) * dr:.1f},{cy - sy * o[k] / 2:.1f}" for k in range(n))
        obot = ' '.join(f"{L + sx * (k + 1) * dr:.1f},{cy + sy * o[k] / 2:.1f} {L + sx * k * dr:.1f},{cy + sy * o[k] / 2:.1f}" for k in reversed(range(n)))
        out.append(f'<polygon points="{otop} {obot}" class="pr"/>')
    for k in range(n):
        out.append(f'<rect x="{L + sx * k * dr:.1f}" y="{cy - sy * c[k] / 2:.1f}" width="{sx * dr:.1f}" height="{sy * c[k]:.1f}" class="hv">'
                   f'<title>{s["label"]}: strip {k + 1}, r = {root + (k + 0.5) * dr:.3f} m, chord {100 * c[k]:.2f} cm</title></rect>')
    words = s['label'].split(' | ')
    for j, w in enumerate(words):
        out.append(f'<text x="{L - 10}" y="{cy + 4 + 14 * (j - (len(words) - 1) / 2):.1f}" class="ft" text-anchor="end">{w}</text>')
y0 = 30 + row * len(specs) + 6
for r in (0.44, 0.8, 1.2, 1.6, 2.0):
    out.append(f'<line x1="{L + sx * (r - root):.1f}" y1="{y0 - 4}" x2="{L + sx * (r - root):.1f}" y2="{y0}" class="fa"/>'
               f'<text x="{L + sx * (r - root):.1f}" y="{y0 + 14}" class="ft" text-anchor="middle">{r:g} m</text>')
out.append(f'<text x="{L}" y="16" class="fl">top view, chord to scale about the pitch axis; radius from the hub</text>')
out.append('</svg>'); print('\n'.join(out))

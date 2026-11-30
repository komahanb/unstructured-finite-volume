"""Inline SVG of the Van der Pol control: the control u(t) and the velocity q_t(t) of the bounds-only and the
floored optimum, from the program's motion records. Colours are the page's tokens."""
import json, sys
def motion(path):
    return [json.loads(l) for l in open(path) if '"motion"' in l][-1]
free, floor = motion(sys.argv[1]), motion(sys.argv[2])
W, H, L, Rm = 760, 430, 64, 20
panels = [('u', 'the control u(t)', -0.2, 1.1, [0, 0.5, 1.0]), ('q_t', 'the velocity dq/dt = x<tspan baseline-shift="sub" font-size="9">1</tspan>', -0.6, 0.1, [-0.5, -0.25, 0.0])]
top = [28, 238]; ph = 160
def X(t): return L + (W - L - Rm) * t / 10.0
def Y(v, k): lo, hi = panels[k][2], panels[k][3]; return top[k] + ph * (hi - v) / (hi - lo)
out = [f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="The control and the velocity of the bounds-only and the floored optimum" style="width:100%;height:auto">']
for k, (key, label, lo, hi, ticks) in enumerate(panels):
    out.append(f'<text x="{L}" y="{top[k] - 10}" class="fl">{label}</text>')
    out.append(f'<line x1="{L}" y1="{top[k]}" x2="{L}" y2="{top[k] + ph}" class="fa"/>')
    out.append(f'<line x1="{L}" y1="{top[k] + ph}" x2="{W - Rm}" y2="{top[k] + ph}" class="fa"/>')
    for v in ticks:
        out.append(f'<line x1="{L}" y1="{Y(v, k):.1f}" x2="{W - Rm}" y2="{Y(v, k):.1f}" class="fg"/><text x="{L - 6}" y="{Y(v, k) + 4:.1f}" class="ft" text-anchor="end">{v:g}</text>')
    for t in range(0, 11, 2):
        out.append(f'<text x="{X(t):.1f}" y="{top[k] + ph + 16}" class="ft" text-anchor="middle">{t}</text>')
    if key == 'q_t':
        out.append(f'<line x1="{L}" y1="{Y(-0.25, k):.1f}" x2="{W - Rm}" y2="{Y(-0.25, k):.1f}" class="ff"/>'
                   f'<text x="{W - Rm - 4}" y="{Y(-0.25, k) - 5:.1f}" class="ft" text-anchor="end">floor −0.25</text>')
    for m, cls, name in ((free, 'c1', 'bounds only'), (floor, 'c2', 'with the floor')):
        pts = ' '.join(f"{X(t):.1f},{Y(v, k):.1f}" for t, v in zip(m['t'], m[key]))
        out.append(f'<polyline points="{pts}" class="{cls}"/>')
        step = 10 if key == 'u' else 5
        for i in range(5 if key == 'u' else 0, len(m['t']), step):
            t, v = m['t'][i], m[key][i]
            out.append(f'<circle cx="{X(t):.1f}" cy="{Y(v, k):.1f}" r="5" class="hv"><title>{name}: t = {t:.2f}, {key} = {v:+.4f}</title></circle>')
out.append(f'<text x="{(L + W - Rm) / 2}" y="{H - 4}" class="ft" text-anchor="middle">time t</text>')
lx = W - Rm - 250
out.append(f'<line x1="{lx}" y1="14" x2="{lx + 24}" y2="14" class="c1"/><text x="{lx + 30}" y="18" class="ft">bounds only</text>'
           f'<line x1="{lx + 120}" y1="14" x2="{lx + 144}" y2="14" class="c2"/><text x="{lx + 150}" y="18" class="ft">with the floor</text>')
out.append('</svg>')
print('\n'.join(out))

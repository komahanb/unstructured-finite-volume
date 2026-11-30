"""Inline SVG of the spacecraft's burn timing. Top: the work of the load over one orbit against the middle of the
burn, at the thrust's limit and the length found, the program's flights (points) and the reference (line), the
speed's peak marked. Bottom: the middle of the burn over the first 20 design iterates of the two runs, and the thrust
over all of them. Colours are the page's tokens: d1 and c1 the program (the run from the limit), c2 the reference, c3 the run
from 4 mN; fg, fa, ft, fl, ff and hv as in the other figures.
    python3 -I burn_svg.py <program sweep: start supplied work per line> <reference json> <log from 4 mN> <log from the limit> <length>"""
import json, sys
sweep = [tuple(float(x) for x in line.split()) for line in open(sys.argv[1]) if line.strip() and 'failed' not in line]
ref = json.load(open(sys.argv[2]))
L_burn = float(sys.argv[5])
T = 5997.788

def path(log):
    middles, thrusts = [], []
    for line in open(log):
        if line.startswith('design iterate'):
            c = [float(x) for x in line.split()[8:15]]
            if len(c) < 7:                      # the trim's iterates, before the burn's
                continue
            sig = -c[3]; lam = c[4] + 1 - sig
            middles.append(T * (sig + lam / 2)); thrusts.append(-c[1] * 5.0)
    return middles, thrusts

runs = [path(sys.argv[3]), path(sys.argv[4])]
W, H, Lm, Rm = 760, 500, 64, 20
top, ph = [36, 310], [190, 150]
def X(t): return Lm + (W - Lm - Rm) * t / T
ylo, yhi = -760.0, 40.0
def Y0(v): return top[0] + ph[0] * (yhi - v) / (yhi - ylo)
bl = (Lm, Lm + 290)                             # the bottom left panel: the middle, iterates 1 to 20
br = (Lm + 366, W - Rm)                         # the bottom right panel: the thrust, every iterate
n_it = max(len(r[0]) for r in runs)
def XL(k): return bl[0] + (bl[1] - bl[0]) * k / 19
def XR(k): return br[0] + (br[1] - br[0]) * k / (n_it - 1)
mlo, mhi = 1500.0, 3500.0
def YL(v): return top[1] + ph[1] * (mhi - v) / (mhi - mlo)
alo, ahi = 3.8, 5.2
def YR(v): return top[1] + ph[1] * (ahi - v) / (ahi - alo)

o = [f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="The work of the load over the middle of the burn; the middle and the thrust at each design iterate" style="width:100%;height:auto">']
# top panel: the sweep
o.append(f'<text x="{Lm}" y="{top[0] - 14}" class="fl">the work of the load over the orbit, J</text>')
o.append(f'<line x1="{Lm}" y1="{top[0]}" x2="{Lm}" y2="{top[0] + ph[0]}" class="fa"/><line x1="{Lm}" y1="{top[0] + ph[0]}" x2="{W - Rm}" y2="{top[0] + ph[0]}" class="fa"/>')
for v in (-600, -400, -200, 0):
    o.append(f'<line x1="{Lm}" y1="{Y0(v):.1f}" x2="{W - Rm}" y2="{Y0(v):.1f}" class="fg"/><text x="{Lm - 6}" y="{Y0(v) + 4:.1f}" class="ft" text-anchor="end">{v}</text>')
for t in range(0, 6001, 1000):
    o.append(f'<text x="{X(t):.1f}" y="{top[0] + ph[0] + 16}" class="ft" text-anchor="middle">{t}</text>')
tp = ref['t_fastest']
o.append(f'<line x1="{X(tp):.1f}" y1="{top[0]}" x2="{X(tp):.1f}" y2="{top[0] + ph[0]}" class="ff"/>'
         f'<text x="{X(tp) + 6:.1f}" y="{top[0] + ph[0] - 8}" class="ft">greatest speed, {tp:.1f} s</text>')
pts = ' '.join(f'{X(s + L_burn / 2):.1f},{Y0(w):.1f}' for s, w in zip(ref['sweep_starts'], ref['sweep_works']))
o.append(f'<polyline points="{pts}" class="c2"/>')
for (s, w, _), rw in zip(sweep, ref['sweep_works']):
    m = s + L_burn / 2
    o.append(f'<circle cx="{X(m):.1f}" cy="{Y0(w):.1f}" r="3.5" class="d1"/>')
    o.append(f'<circle cx="{X(m):.1f}" cy="{Y0(w):.1f}" r="7" class="hv"><title>middle {m:.1f} s: the program {w:.3f} J, the reference {rw:.3f} J</title></circle>')
o.append(f'<text x="{(Lm + W - Rm) / 2}" y="{top[0] + ph[0] + 34}" class="ft" text-anchor="middle">the middle of the burn, s after apogee (5 mN for {L_burn:.1f} s)</text>')
lx, ly = Lm + 14, top[0] + 18
o.append(f'<circle cx="{lx + 6}" cy="{ly - 4}" r="3.5" class="d1"/><text x="{lx + 16}" y="{ly}" class="ft">the program</text>'
         f'<line x1="{lx}" y1="{ly + 14}" x2="{lx + 12}" y2="{ly + 14}" class="c2"/><text x="{lx + 16}" y="{ly + 18}" class="ft">the reference</text>')
# bottom panels: the design paths
def frame(x0, x1, label):
    o.append(f'<text x="{x0}" y="{top[1] - 14}" class="fl">{label}</text>')
    o.append(f'<line x1="{x0}" y1="{top[1]}" x2="{x0}" y2="{top[1] + ph[1]}" class="fa"/><line x1="{x0}" y1="{top[1] + ph[1]}" x2="{x1}" y2="{top[1] + ph[1]}" class="fa"/>')
frame(*bl, 'the middle of the burn, s')
frame(*br, 'the thrust, mN')
for v in (1500, 2000, 2500, 3000, 3500):
    o.append(f'<line x1="{bl[0]}" y1="{YL(v):.1f}" x2="{bl[1]}" y2="{YL(v):.1f}" class="fg"/><text x="{bl[0] - 6}" y="{YL(v) + 4:.1f}" class="ft" text-anchor="end">{v}</text>')
for v in (4.0, 4.5, 5.0):
    o.append(f'<line x1="{br[0]}" y1="{YR(v):.1f}" x2="{br[1]}" y2="{YR(v):.1f}" class="fg"/><text x="{br[0] - 6}" y="{YR(v) + 4:.1f}" class="ft" text-anchor="end">{v:.1f}</text>')
for it in (1, 5, 10, 15, 20):
    o.append(f'<text x="{XL(it - 1):.1f}" y="{top[1] + ph[1] + 16}" class="ft" text-anchor="middle">{it}</text>')
for it in (1, 20, 40, 60, 80, 100):
    if it <= n_it:
        o.append(f'<text x="{XR(it - 1):.1f}" y="{top[1] + ph[1] + 16}" class="ft" text-anchor="middle">{it}</text>')
m = ref['middle']
o.append(f'<line x1="{bl[0]}" y1="{YL(m):.1f}" x2="{bl[1]}" y2="{YL(m):.1f}" class="ff"/>'
         f'<text x="{bl[1] - 4}" y="{YL(m) - 6:.1f}" class="ft" text-anchor="end">the reference, {m:.1f} s</text>')
o.append(f'<line x1="{br[0]}" y1="{YR(5.0):.1f}" x2="{br[1]}" y2="{YR(5.0):.1f}" class="ff"/>'
         f'<text x="{br[1] - 4}" y="{YR(5.0) - 6:.1f}" class="ft" text-anchor="end">the limit, the optimum</text>')
for (mids, thr), cls, name in ((runs[0], 'c3', 'from 4 mN'), (runs[1], 'c1', 'from the limit')):
    pts = ' '.join(f'{XL(k):.1f},{YL(v):.1f}' for k, v in enumerate(mids[:20]))
    o.append(f'<polyline points="{pts}" class="{cls}"/>')
    for k, v in enumerate(mids[:20]):
        o.append(f'<circle cx="{XL(k):.1f}" cy="{YL(v):.1f}" r="5" class="hv"><title>{name}: iterate {k + 1}, middle {v:.2f} s</title></circle>')
    pts = ' '.join(f'{XR(k):.1f},{YR(v):.1f}' for k, v in enumerate(thr))
    o.append(f'<polyline points="{pts}" class="{cls}"/>')
    for k, v in enumerate(thr):
        o.append(f'<circle cx="{XR(k):.1f}" cy="{YR(v):.1f}" r="4" class="hv"><title>{name}: iterate {k + 1}, thrust {v:.4f} mN</title></circle>')
o.append(f'<text x="{(bl[0] + bl[1]) / 2}" y="{H - 4}" class="ft" text-anchor="middle">design iterate</text>')
o.append(f'<text x="{(br[0] + br[1]) / 2}" y="{H - 4}" class="ft" text-anchor="middle">design iterate</text>')
lx, ly = br[0] + 14, top[1] + ph[1] - 40
o.append(f'<line x1="{lx}" y1="{ly - 4}" x2="{lx + 22}" y2="{ly - 4}" class="c1"/><text x="{lx + 28}" y="{ly}" class="ft">from the limit</text>'
         f'<line x1="{lx}" y1="{ly + 12}" x2="{lx + 22}" y2="{ly + 12}" class="c3"/><text x="{lx + 28}" y="{ly + 16}" class="ft">from 4 mN</text>')
o.append('</svg>')
print('\n'.join(o))

"""Draw a designed blade as an SVG: the planform (chord strips, the leading edge at y = +c/2 as the program's
section has it), the thickness along the span, and at a few stations the NACA 00xx outline of the strip's
chord and greatest thickness. The program's beam section is the box of that chord and thickness; the outline
shows the wing the same two numbers describe. Usage: draw_blade.py design.json out.svg [title]
design.json: {"root": 0.44, "tip": 2.0, "thickness": [m per strip], "chord": [m per strip] or a number}"""
import sys, json, math
d = json.load(open(sys.argv[1])); out = sys.argv[2]; title = sys.argv[3] if len(sys.argv) > 3 else ''
root, tip = d.get('root', 0.44), d.get('tip', 2.0)
t = d['thickness']; n = len(t)
c = d['chord'] if isinstance(d['chord'], list) else [d['chord']] * n
L = tip - root; edges = [root + L * k / n for k in range(n + 1)]
W, X0, sx = 760, 60, 640 / L
def X(r): return X0 + (r - root) * sx
# planform: y = +c/2 leading edge at the top
cy, sy = 120, 420.0
top = ' '.join(f"{X(edges[k]):.1f},{cy - sy * c[k] / 2:.1f} {X(edges[k + 1]):.1f},{cy - sy * c[k] / 2:.1f}" for k in range(n))
bot = ' '.join(f"{X(edges[k + 1]):.1f},{cy + sy * c[k] / 2:.1f} {X(edges[k]):.1f},{cy + sy * c[k] / 2:.1f}" for k in reversed(range(n)))
# thickness: side view, exaggerated
ty, st = 300, 1600.0
ttop = ' '.join(f"{X(edges[k]):.1f},{ty - st * t[k] / 2:.1f} {X(edges[k + 1]):.1f},{ty - st * t[k] / 2:.1f}" for k in range(n))
tbot = ' '.join(f"{X(edges[k + 1]):.1f},{ty + st * t[k] / 2:.1f} {X(edges[k]):.1f},{ty + st * t[k] / 2:.1f}" for k in reversed(range(n)))
def naca(cc, tt, x0, y0, scale, m=40):
    tc = tt / cc; pts = []
    for i in range(m + 1):
        xb = (1 - math.cos(math.pi * i / m)) / 2
        yt = 5 * tc * (0.2969 * math.sqrt(xb) - 0.1260 * xb - 0.3516 * xb**2 + 0.2843 * xb**3 - 0.1036 * xb**4)
        pts.append((xb, yt))
    up = [(x0 + scale * cc * (0.5 - xb), y0 - scale * cc * yt) for xb, yt in pts]          # leading edge at +c/2
    lo = [(x0 + scale * cc * (0.5 - xb), y0 + scale * cc * yt) for xb, yt in reversed(pts)]
    return ' '.join(f"{a:.1f},{b:.1f}" for a, b in up + lo)
stations = [0, n // 3, 2 * n // 3, n - 1]
secs = ''.join(f'<polygon class="sec" points="{naca(c[k], t[k], 120 + 170 * i, 440, 520)}"/>'
               f'<text x="{120 + 170 * i}" y="490" class="lab" text-anchor="middle">strip {k + 1}: c {100 * c[k]:.1f} cm, t {100 * t[k]:.2f} cm</text>'
               for i, k in enumerate(stations))
svg = f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} 510" role="img" aria-label="{title}">
<style>.pl{{fill:var(--accent-soft,#cfe3f5);stroke:var(--accent,#1f6fb2);stroke-width:1.2}}
.th{{fill:var(--warm-soft,#f6dcc8);stroke:var(--warm,#b5562a);stroke-width:1.2}}
.sec{{fill:var(--accent-soft,#cfe3f5);stroke:var(--accent,#1f6fb2);stroke-width:1}}
.lab{{font:12px sans-serif;fill:var(--ink,#333)}} .ax{{stroke:var(--muted,#999);stroke-dasharray:3 3}}</style>
<text x="{X0}" y="22" class="lab">planform, chord to scale (leading edge up)</text>
<line class="ax" x1="{X0}" y1="{cy}" x2="{X0 + 640}" y2="{cy}"/>
<polygon class="pl" points="{top} {bot}"/>
<text x="{X0}" y="232" class="lab">thickness along the span, drawn 3.8 times the chord's scale</text>
<line class="ax" x1="{X0}" y1="{ty}" x2="{X0 + 640}" y2="{ty}"/>
<polygon class="th" points="{ttop} {tbot}"/>
<text x="{X0}" y="{ty + 40}" class="lab">root r = {root} m</text><text x="{X0 + 640}" y="{ty + 40}" class="lab" text-anchor="end">tip r = {tip} m</text>
<text x="{X0}" y="395" class="lab">NACA 00xx outlines of four strips' chord and greatest thickness (the beam's section is their box)</text>
{secs}
</svg>'''
open(out, 'w').write(svg); print('wrote', out)

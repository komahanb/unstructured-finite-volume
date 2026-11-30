"""Inline SVG figures of the spacecraft's burn timing, drawn from sat_post.json (sat_extract.py), as HTML fragments for
the gallery page: each figure's panels, their hover data and a table view. Colours are the page's tokens and follow
the entity on every figure: s0 the flight without the burn, s1 the burn found from the thrust's limit (and the program's
flights at its thrust and length), s2 the run begun at 4 mN; the reference is a dashed line.
    python3 -I sat_svg.py sat_post.json <out dir>"""
import json, math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from svgkit import Panel, legend, table, figure, esc, write as write_to   # noqa: E402

D = json.load(open(sys.argv[1]))
OUT = sys.argv[2]
os.makedirs(OUT, exist_ok=True)
B, F, O = D['burn'], D['flight'], D['off']
T = D['setup']['duration']
t0, L = B['start'], B['length']
RUN = {'design_from_limit': ('s1', 'begun at the limit, 5 mN'), 'design_from_4mN': ('s2', 'begun at 4 mN, capped at 100')}


def sci(x, d=1):
    m, e = f'{x:.{d}e}'.split('e')
    return f'{m}×10<sup>{"−" if int(e) < 0 else ""}{abs(int(e))}</sup>'


SUP = str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹')


def usci(x, d=1):
    m, e = f'{x:.{d}e}'.split('e')
    return f'{m.replace("-", "−")}×10' + str(int(e)).translate(SUP)


def write(name, text):
    write_to(OUT, name, text)


def shade(p, a, b, text=None):
    """The burn's arc as a band behind the series, with an optional label at its top."""
    p.body.insert(0, f'<rect class="arc" x="{p.X(a):.2f}" y="{p.yt_px}" width="{p.X(b) - p.X(a):.2f}" '
                     f'height="{p.yb - p.yt_px}"/>')
    if text:
        p.front.append(f'<text class="btext" x="{(p.X(a) + p.X(b)) / 2:.1f}" y="{p.yt_px + 10}" '
                       f'text-anchor="middle">{text}</text>')


def vline(p, x, text, anchor='start', dy=0, at='top'):
    p.body.append(f'<line class="bound" x1="{p.X(x):.2f}" x2="{p.X(x):.2f}" y1="{p.yt_px}" y2="{p.yb}"/>')
    dx = 4 if anchor == 'start' else -4
    y = p.yt_px + 22 + dy if at == 'top' else p.yb - 8 - dy
    p.front.append(f'<text class="btext" x="{p.X(x) + dx:.1f}" y="{y}" text-anchor="{anchor}">{text}</text>')


def every(xs, n):
    return [x for i, x in enumerate(xs) if i % n == 0]


# ---------------------------------------------------------------- Figure 1: the burn on its orbit
def orbit_svg():
    S, M = 380, 22
    xs, ys = np.array(F['plane']['x']), np.array(F['plane']['y'])
    R = D['setup']['radius'] / 1e3
    span = 7900.0
    k = (S - 2 * M) / (2 * span)
    X = lambda x: S / 2 + k * x
    Y = lambda y: S / 2 - k * y
    t = np.array(F['t'])
    pts = ' '.join(f'{X(a):.2f},{Y(b):.2f}' for a, b in zip(xs, ys))
    arc = (t >= t0) & (t <= t0 + L)
    # the arc drawn densely: the records' points inside it with its ends interpolated
    ta = np.concatenate([[t0], t[arc], [t0 + L]])
    xa, ya = np.interp(ta, t, xs), np.interp(ta, t, ys)
    apts = ' '.join(f'{X(a):.2f},{Y(b):.2f}' for a, b in zip(xa, ya))
    kp = int(np.argmin(np.hypot(xs, ys)))
    g = [f'<circle class="earth" cx="{X(0):.2f}" cy="{Y(0):.2f}" r="{k * R:.2f}"/>',
         f'<text class="btext" x="{X(0):.1f}" y="{Y(0) + 40:.1f}" text-anchor="middle">Earth</text>',
         f'<text class="btext" x="{X(0):.1f}" y="{Y(0) + 54:.1f}" text-anchor="middle">equatorial radius {R:.0f} km</text>',
         f'<polyline class="ln s1" style="stroke-width:1.4" points="{pts}"/>',
         f'<polyline class="ln s1" style="stroke-width:6" points="{apts}"/>',
         f'<circle class="dot s0f" cx="{X(xs[0]):.2f}" cy="{Y(ys[0]):.2f}" r="4.5" tabindex="0" '
         f'data-tip="{F["altitude_km"][0]:.1f} km|the start, at the apogee, t = 0 s"/>',
         f'<text class="btext" x="{X(xs[0]) + 8:.1f}" y="{Y(ys[0]) - 8:.1f}">start, apogee, {F["altitude_km"][0]:.0f} km</text>',
         f'<circle class="dot s0f" cx="{X(xs[kp]):.2f}" cy="{Y(ys[kp]):.2f}" r="4.5" tabindex="0" '
         f'data-tip="{F["altitude_km"][kp]:.1f} km|the perigee\'s record, t = {t[kp]:.1f} s"/>',
         f'<circle class="dot s1f" cx="{X(xa[0]):.2f}" cy="{Y(ya[0]):.2f}" r="4" tabindex="0" '
         f'data-tip="{t0:.3f} s|the burn begins"/>',
         f'<circle class="dot s1f" cx="{X(xa[-1]):.2f}" cy="{Y(ya[-1]):.2f}" r="4" tabindex="0" '
         f'data-tip="{t0 + L:.3f} s|the burn ends"/>',
         f'<text class="btext" x="{X(xs[kp]) - 8:.1f}" y="{Y(ys[kp]) + 4:.1f}" text-anchor="end">perigee, {min(F["altitude_km"]):.0f} km</text>',
         f'<text class="btext" x="{X(xa[-1]) - 6:.1f}" y="{Y(ya[-1]) - 10:.1f}" text-anchor="end">burn, {L:.0f} s at 5 mN</text>']
    # the direction of motion, a quarter of the way round
    kq = len(t) // 4
    a0, a1 = (xs[kq - 3], ys[kq - 3]), (xs[kq + 3], ys[kq + 3])
    g.append(f'<line class="ln s1" style="stroke-width:1.6" x1="{X(a0[0]):.2f}" y1="{Y(a0[1]):.2f}" x2="{X(a1[0]):.2f}" '
             f'y2="{Y(a1[1]):.2f}" marker-end="url(#arrow)"/>')
    g.append(f'<text class="btext" x="{X(a1[0]) + 8:.1f}" y="{Y(a1[1]) + 14:.1f}">direction of flight</text>')
    defs = ('<defs><marker id="arrow" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" '
            'orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 Z" class="s1f"/></marker></defs>')
    return (f'<div class="panel"><div class="ptitle">The orbit in its plane, to scale</div>'
            f'<svg class="chart" viewBox="0 0 {S} {S}" role="img" aria-label="The orbit drawn to scale about the Earth, '
            f'with the burn arc about the perigee">{defs}' + ''.join(g) + '</svg></div>')


pa = Panel('Altitude', 'time t, s', 'altitude, km', (0, T), (300, 1200), xt=[0, 1500, 3000, 4500, 6000], digits=4,
           xunit=' s', yunit=' km', xname='t')
shade(pa, t0, t0 + L, 'burn')
pa.line(F['t'], F['altitude_km'], 's1', 'altitude')
pv = Panel('Speed', 'time t, s', 'speed, km/s', (0, T), (7.0, 8.0), xt=[0, 1500, 3000, 4500, 6000], digits=5,
           xunit=' s', yunit=' km/s', xname='t')
shade(pv, t0, t0 + L, 'burn')
pv.line(F['t'], [v / 1e3 for v in F['speed']], 's1', 'speed')
fig = figure('fig-orbit',
             f'<b>Figure 1.</b> The flight with the burn found. Left, the orbit to scale in its own plane, from the '
             f'records of the centre of mass: it starts at the apogee and the burn, drawn thick, straddles the perigee. '
             f'Right, the altitude and the speed over the period of {T:.3f} s, the burn\'s arc shaded. A parabola through '
             f'the records about the fastest one puts the speed\'s peak at {B["speed_peak_fit"]:.2f} s; the burn\'s '
             f'middle is {B["middle"]:.3f} s.',
             [orbit_svg(), pa.svg('Altitude against time with the burn shaded'),
              pv.svg('Speed against time with the burn shaded')],
             '', table('Every tenth record of the flight with the burn', ['t, s', 'altitude, km', 'speed, m/s'],
                       [[f'{a:.1f}', f'{b:.3f}', f'{c:.3f}'] for a, b, c in
                        zip(every(F['t'], 10), every(F['altitude_km'], 10), every(F['speed'], 10))]),
             cols='two orbit')
write('fig_orbit', fig)

# ---------------------------------------------------------------- Figure 2: the burn and the energy
TD = D['thrust_dense']
pt = Panel('Thrust about the perigee', 'time t, s', 'thrust, mN', (2600, 3400), (0, 5.6),
           xt=[2600, 2800, 3000, 3200, 3400], digits=4, xunit=' s', yunit=' mN', xname='t')
pt.bound(5.0, 'the limit, 5 mN')
sel = [i for i, x in enumerate(TD['t']) if 2600 <= x <= 3400]
pt.line([TD['t'][i] for i in sel], [TD['mN'][i] for i in sel], 's1', 'thrust')
vline(pt, B['speed_peak_fit'], 'speed peak', at='bottom')
pp = Panel('Power of the thrust and of the air', 'time t, s', 'power, W', (0, T), (0, 42),
           xt=[0, 1500, 3000, 4500, 6000], digits=4, xunit=' s', yunit=' W', xname='t')
pp.line(O['t'], [-p for p in O['power']], 's0', 'air, flight without the burn')
keep = [0] + [i for i, x in enumerate(TD['t']) if t0 - 20 <= x <= t0 + L + 20] + [len(TD['t']) - 1]
pp.line([TD['t'][i] for i in keep], [TD['power'][i] for i in keep], 's1', 'thrust along the body\'s x axis')
pe = Panel('Energy supplied so far', 'time t, s', 'work of the load, kJ', (0, T), (-8, 3),
           xt=[0, 1500, 3000, 4500, 6000], yt=[2, 0, -2, -4, -6, -8], digits=6, xunit=' s', yunit=' kJ', xname='t')
pe.bound(0.0, '')
shade(pe, t0, t0 + L)
pe.line(O['t'], [w / 1e3 for w in O['supplied']], 's0', 'without the burn')
pe.line(F['t'], [w / 1e3 for w in F['supplied']], 's1', 'with the burn found')
pe.front.append(f'<text class="btext" x="{pe.X(T) - 2:.1f}" y="{pe.Y(O["supplied"][-1] / 1e3) - 6:.1f}" text-anchor="end">'
                f'{O["supplied"][-1]:.2f} J</text>'.replace('-', '−'))
pe.front.append(f'<text class="btext" x="{pe.X(T) - 2:.1f}" y="{pe.Y(0) - 6:.1f}" text-anchor="end">'
                f'{usci(F["supplied"][-1])} J</text>')
fig = figure('fig-energy',
             f'<b>Figure 2.</b> The burn and the energy. Left, the thrust of the burn found, F sin<sup>2</sup> of its '
             f'phase, at the limit for {L:.3f} s. Middle, the power of the thrust along the body\'s x axis, which peaks '
             f'at {max(TD["power"]):.1f} W, and of the air in the flight without the burn, at most '
             f'{max(-p for p in O["power"]):.2f} W, with a dip at the perigee, where the panels turn edge-on to the air. Right, the program\'s record of the energy supplied so far: the air '
             f'removes {-O["supplied"][-1]:.2f} J over the orbit, and with the burn the energy at the end equals the '
             f'energy at the start, the law of the design being active.',
             [pt.svg('Thrust against time about the perigee'), pp.svg('Power of the thrust and of the air against time'),
              pe.svg('Energy supplied so far against time, with and without the burn')],
             legend([('s0', 'flight without the burn', 'line'), ('s1', 'flight with the burn found', 'line')]),
             table('Every tenth record of the energy supplied so far, J', ['t, s', 'without the burn', 'with the burn'],
                   [[f'{a:.1f}', f'{b:.3f}', f'{c:.3f}'] for a, b, c in
                    zip(every(F['t'], 10), every(O['supplied'], 10), every(F['supplied'], 10))]))
write('fig_energy', fig)

# ---------------------------------------------------------------- Figure 3: why the perigee
SW, RF = D['sweep'], D['reference']
Lsw = RF['length']
ps = Panel('Work of the load over the orbit, by the burn\'s middle', 'middle of the burn, s', 'work W, J', (0, T),
           (-760, 60), xt=[0, 1500, 3000, 4500, 6000], digits=5, xunit=' s', yunit=' J', xname='middle', w=760, h=280)
ps.bound(0.0, 'W = 0, the energy restored')
mid_ref = [s + Lsw / 2 for s in RF['sweep_starts']]
ps.line(mid_ref, RF['sweep_works'], 'ref', 'reference')
mid = [s + Lsw / 2 for s in SW['start']]
ps.line(mid, SW['supplied'], 's1', 'program', only_dots=True)
vline(ps, B['speed_peak_fit'], f'speed peak, {B["speed_peak_fit"]:.1f} s', anchor='end', at='bottom')
fig = figure('fig-sweep',
             f'<b>Figure 3.</b> Why the burn straddles the perigee. The work of the load over the orbit for a burn of '
             f'5 mN and {Lsw:.3f} s, the reference\'s length, against its middle: the program\'s flights at 25 starts and '
             f'the reference\'s independent integration of the centre of mass. The thrust does the most work where the '
             f'speed is greatest, so the work peaks about the perigee, and there it just restores the energy the air '
             f'removes. The program\'s flights and the reference agree to within '
             f'{float(np.abs(np.array(SW["supplied"]) - np.array(RF["sweep_works"])).max()):.2f} J of '
             f'{max(abs(w) for w in SW["supplied"]):.0f} J.',
             [ps.svg('Work over the orbit against the middle of the burn, program and reference')],
             legend([('s1', 'program, one flight a start', 'dot'), ('ref', 'reference, burn_timing.py', 'dash')]),
             table('The sweep of starts', ['start, s', 'middle, s', 'program W, J', 'reference W, J'],
                   [[f'{a:.3f}', f'{a + Lsw / 2:.3f}', f'{b:.4f}', f'{c:.4f}'] for a, b, c in
                    zip(SW['start'], SW['supplied'], RF['sweep_works'])]), cols='one')
write('fig_sweep', fig)

# ---------------------------------------------------------------- Figure 4: the design iterations
R = D['runs']
spec = [('impulse', 'Impulse', 'impulse, N s', (0.9, 1.55), 7, ' N s', False),
        ('kkt', 'Stationarity |dJ/ds + A<sup>T</sup>μ|', 'stationarity', (1e-9, 10.0), 3, '', True),
        ('thrust_mN', 'Thrust', 'thrust, mN', (3.8, 5.2), 5, ' mN', False),
        ('middle', 'Middle of the burn', 'middle, s', (1500, 3600), 6, ' s', False),
        ('length', 'Length of the burn', 'length, s', (300, 650), 5, ' s', False),
        ('mu_energy', 'Multiplier of the energy law', 'μ', (0.6, 1.05), 6, '', False)]
panels = []
for key, title, ylab, yd, dg, unit, logy in spec:
    p = Panel(title, 'design iterate', ylab, (1, 100), yd, xt=[1, 20, 40, 60, 80, 100], logy=logy, digits=dg,
              yunit=unit, xname='iterate')
    if key == 'kkt':
        p.bound(1.005e-7, 'tolerance applied, ' + usci(1.005e-7))
    if key == 'thrust_mN':
        p.bound(5.0, 'the limit')
    if key == 'middle':
        p.bound(B['speed_peak_fit'], 'speed peak')
    if key == 'mu_energy':
        p.bound(RF['mu_energy'], f'reference {RF["mu_energy"]:.6f}')
    if key == 'impulse':
        p.bound(RF['impulse'], f'reference {RF["impulse"]:.7f} N s')
    for name, (cls, label) in RUN.items():
        p.line(R[name]['k'], R[name][key], cls, label)
    panels.append(p.svg(f'{title} against the design iterate for the two runs'))
fig = figure('fig-design',
             f'<b>Figure 4.</b> The design iterations of BFGS from the thrust\'s limit and from 4 mN, both from 1500 s for '
             f'600 s. The run from the limit meets the conditions of Karush, Kuhn and Tucker at its iterate '
             f'{R["design_from_limit"]["k"][-1]}; the run from 4 mN ends at its cap of 100 iterates with the stationarity '
             f'at {sci(R["design_from_4mN"]["kkt"][-1])}, still moving along the split of the impulse between thrust and '
             f'length.',
             panels, legend([(RUN[n][0], RUN[n][1], 'line') for n in RUN]),
             table('The last iterate of each run', ['run', 'iterate', 'impulse, N s', 'thrust, mN', 'middle, s',
                                                     'length, s', 'stationarity', 'μ'],
                   [[RUN[n][1], R[n]['k'][-1], f'{R[n]["impulse"][-1]:.7f}', f'{R[n]["thrust_mN"][-1]:.4f}',
                     f'{R[n]["middle"][-1]:.3f}', f'{R[n]["length"][-1]:.3f}', f'{R[n]["kkt"][-1]:.2e}',
                     f'{R[n]["mu_energy"][-1]:.6f}'] for n in RUN]))
write('fig_design', fig)

# ---------------------------------------------------------------- Figure 5: the derivative check
CK = D['checks']
panels, rows = [], []
for name, title in (('derivative_check_generic_ends', 'Generic ends of the arc'),
                    ('derivative_check_end_on_stage', 'An end of the arc on a stage of SDIRK(4)')):
    p = Panel(title, '', 'relative difference', (0, 3), (1e-13, 1.0), logy=True, xt=[],
              digits=2, xname='')
    for j, r in enumerate(CK[name]['rows']):
        rel = lambda x: max(abs(x - r['reverse']) / abs(r['reverse']), 1e-13)
        cx = p.X(j + 0.5)
        pts = [(cx - 16, rel(r['expansion']), 'dot s1f', f'{rel(r["expansion"]):.1e}|expansion along the {r["coordinate"]}')]
        for q, (dx, cls) in zip(r['fd'], ((0, 'dot s0f'), (16, 'face s0'))):
            pts.append((cx + dx, rel(q['d']), cls, f'{rel(q["d"]):.1e}|central difference, step {q["h"]:g}, {r["coordinate"]}'))
        for x, y, cls, tip in pts:
            p.front.append(f'<circle class="{cls}" cx="{x:.2f}" cy="{p.Y(y):.2f}" r="4.5" tabindex="0" data-tip="{esc(tip)}"/>')
        p.front.append(f'<text class="tick" x="{cx:.1f}" y="{p.yb + 15}" text-anchor="middle">{r["coordinate"]}</text>')
        rows.append([title, r['coordinate'], f'{r["reverse"]:.10g}', f'{rel(r["expansion"]):.1e}'] +
                    [f'{q["h"]:g}: {rel(q["d"]):.1e}' for q in r['fd']])
    panels.append(p.svg(f'Relative differences of the derivatives from the reverse sweep, {title.lower()}'))
fig = figure('fig-derivatives',
             '<b>Figure 5.</b> The derivatives of the work over 800 s about the perigee, 80 steps, a burn of 4 mN: the '
             'expansion of the motion along the design and central differences of the program\'s own flights, each '
             'against the reverse sweep, at two steps a coordinate. With generic ends every method agrees; the '
             'derivative along the start is small, 0.038 J/s, so its relative differences are larger. With an end of '
             'the arc on a stage of the scheme the work is only once differentiable there, and the central differences '
             'along the start and the length err in proportion to their step, ten times the error for ten times the '
             'step, while the expansion and the reverse sweep still agree.',
             panels, legend([('s1', 'expansion against reverse', 'dot'), ('s0', 'central difference, smaller step', 'dot'),
                             ('', 'central difference, larger step', 'face')]),
             table('The derivatives of the work and their relative differences from the reverse sweep',
                   ['case', 'coordinate', 'reverse sweep', 'expansion', 'central difference', 'central difference'], rows))
write('fig_derivatives', fig)

# ---------------------------------------------------------------- Figure 6: the attitude
U = D['unsettled']
pq = Panel('Pitch of the body over the orbit', 'time t, s', 'pitch, degrees', (0, T), (-11, 8),
           xt=[0, 1500, 3000, 4500, 6000], digits=4, xunit=' s', yunit='°', xname='t')
shade(pq, t0, t0 + L)
pq.bound(0.0, '')
pq.line(U['t'], U['pitch'], 's0', 'at the local vertical\'s rate alone, no burn')
pq.line(F['t'], F['pitch'], 's1', 'settled, with the burn found')
pm = Panel('The thrust\'s axis and the velocity over the arc', 'time t, s', 'angle, degrees', (2700, 3300), (-3, 3),
           xt=[2700, 2850, 3000, 3150, 3300], digits=4, xunit=' s', yunit='°', xname='t')
shade(pm, t0, t0 + L)
pm.bound(0.0, '')
sel = [i for i, x in enumerate(F['t']) if 2700 <= x <= 3300]
pm.line([F['t'][i] for i in sel], [F['pitch'][i] for i in sel], 's1', 'pitch of the body x axis')
pm.line([F['t'][i] for i in sel], [F['gamma'][i] for i in sel], 'ref', 'flight-path angle of the velocity')
fig = figure('fig-attitude',
             f'<b>Figure 6.</b> The attitude. Left, the pitch of the body\'s x axis above the local horizontal. The '
             f'spacecraft starts with a pitch rate of 1.162×10<sup>−4</sup> rad/s beside the local vertical\'s, with which its '
             f'libration of about ±7° crosses zero at the perigee; at the local vertical\'s rate alone it pitches '
             f'{U["pitch"][int(np.argmin(F["altitude_km"]))]:.1f}° there. The burn changes the pitch by at most '
             f'{sci(float(np.abs(np.array(F["pitch"]) - np.array(O["pitch"])).max()))}°, so the two curves differ by their '
             f'starting rates alone. Right, over the arc, the pitch of the thrust\'s axis '
             f'and the flight-path angle of the velocity; the angle between the axis and the velocity reaches '
             f'{B["misalign_arc"]:.2f}° at the arc\'s ends.',
             [pq.svg('Pitch against time for the settled and the unsettled flights'),
              pm.svg('Pitch and flight-path angle over the arc')],
             legend([('s1', 'settled flight, with the burn found', 'line'),
                     ('s0', 'at the local vertical\'s rate alone, without the burn', 'line'),
                     ('ref', 'flight-path angle', 'dash')]),
             table('Every tenth record of the pitch, degrees', ['t, s', 'settled, with the burn', 'unsettled, no burn',
                                                               'flight-path angle'],
                   [[f'{a:.1f}', f'{b:.3f}', f'{c:.3f}', f'{d:.3f}'] for a, b, c, d in
                    zip(every(F['t'], 10), every(F['pitch'], 10), every(U['pitch'], 10), every(F['gamma'], 10))]))
write('fig_attitude', fig)

# ---------------------------------------------------------------- the summary table
B4, RL = D['burn_4mN'], R['design_from_limit']
LIM = 1e3 * D['setup']['thrust_limit']                      # the thrust's limit in mN, the scale of the thrust in both
per_mN = lambda mu, scale: mu * scale / LIM               # d(impulse)/d(limit): J = I/I_s, the bound F/F_lim <= 1
at_limit = lambda f: f'{1e3 * f:.4f}' + (', the limit' if abs(1e3 * f - LIM) < 1e-9 else '')
rows = [('Thrust, mN', at_limit(B['thrust']), at_limit(RF['thrust']), at_limit(B4['thrust'])),
        ('Start, s', f'{B["start"]:.3f}', f'{RF["start"]:.3f}', f'{B4["start"]:.3f}'),
        ('Length, s', f'{B["length"]:.3f}', f'{RF["length"]:.3f}', f'{B4["length"]:.3f}'),
        ('Middle, s', f'{B["middle"]:.3f}', f'{RF["middle"]:.3f}', f'{B4["middle"]:.3f}'),
        ('Impulse, N s', f'{B["impulse"]:.7f}', f'{RF["impulse"]:.7f}', f'{B4["impulse"]:.7f}'),
        ('Multiplier of the energy law', f'{B["mu_energy"]:.6f}', f'{RF["mu_energy"]:.6f}', f'{R["design_from_4mN"]["mu_energy"][-1]:.6f}'),
        ('Impulse saved per mN of a higher limit, N s', sci(per_mN(B['mu_bounds'][1], B['impulse_scale']), 3),
         sci(per_mN(RF['mu_thrust'], RF['I_s']), 3), 'the bound inactive'),
        ('Design iterates, how it ended', f'{RL["k"][-1]}, stationarity {sci(RL["kkt"][-1])}',
         f'Newton at the limit, stationarity {sci(RF["stationarity"])}; SLSQP from 4 mN agrees in '
         f'{RF["slsqp"]["iterates"]} iterates',
         f'100, the cap, stationarity {sci(R["design_from_4mN"]["kkt"][-1])}')]
body = ''.join(f'<tr><td>{a}</td><td class="num">{b}</td><td class="num">{c}</td><td class="num">{d}</td></tr>'
               for a, b, c, d in rows)
write('tab_summary', '<div class="scroll"><table class="summary"><caption>The burn found, the reference and the run '
      'from 4 mN</caption><thead><tr><th></th><th class="num">Program, from the limit</th><th class="num">Reference, '
      'burn_timing.py</th><th class="num">Program, from 4 mN</th></tr></thead><tbody>' + body + '</tbody></table></div>')
print('figures written to', OUT)

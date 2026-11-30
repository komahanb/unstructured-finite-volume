"""Inline SVG figures of the hover rotor blade, drawn from rotor_post.json (rotor_extract.py). Each figure is an HTML
fragment: a figure with its panels, one SVG each so that the panels reflow at a phone's width, the data of each
panel's hover readout as JSON, and a table view. Colours and type are the page's tokens: s0, s1 and s2 are the
uniform blade and the optima at r_P = 0.05 and 0.005 kg/W, q0 to q6 the failure index in sevenths of the bound and
qx above it.
    python3 -I rotor_svg.py rotor_post.json <out dir>"""
import html, json, math, os, sys
import numpy as np

D = json.load(open(sys.argv[1]))
OUT = sys.argv[2]
os.makedirs(OUT, exist_ok=True)
NAMES = ['initial', 'power', 'physical']
LABEL = {'initial': 'uniform blade', 'power': 'optimum, r<sub>P</sub> = 0.05 kg/W',
         'physical': 'optimum, r<sub>P</sub> = 0.005 kg/W'}
PLAIN = {'initial': 'uniform blade', 'power': 'optimum rP 0.05', 'physical': 'optimum rP 0.005'}
CLS = {'initial': 's0', 'power': 's1', 'physical': 's2'}
W, H = 380, 236
ML, MR, MT, MB = 52, 14, 12, 40
ROOT, STRIP = 0.44, 1.56 / 32
EDGES = [ROOT + k * STRIP for k in range(33)]
CENTRES = [ROOT + (k + 0.5) * STRIP for k in range(32)]
_uid = [0]


def esc(s):
    return html.escape(str(s), quote=True)


def uid(prefix):
    _uid[0] += 1
    return f'{prefix}{_uid[0]}'


def ticks(lo, hi, n=5):
    span = hi - lo
    step = 10 ** math.floor(math.log10(span / n))
    for m in (1, 2, 2.5, 5, 10):
        if span / (step * m) <= n:
            step *= m
            break
    out, v = [], math.ceil(lo / step - 1e-9) * step
    while v <= hi + 1e-9 * span:
        out.append(round(v, 10))
        v += step
    return out


def tick_text(v):
    if v == 0:
        return '0'
    a = abs(v)
    if a >= 10000:
        return f'{v / 1000:g}K'
    if a >= 1000:
        return f'{v:,.0f}'
    return f'{v:g}'


class Panel:
    """One chart: a plot box with hairline grid, ticks and axis labels, series drawn as lines, steps or bars."""

    def __init__(self, title, xlabel, ylabel, xdom, ydom, logy=False, xt=None, yt=None, digits=4, xunit='',
                 yunit='', xname='x', w=W, h=H, logx=False):
        self.title, self.xlabel, self.ylabel, self.xdom, self.ydom, self.logy = title, xlabel, ylabel, xdom, ydom, logy
        self.logx = logx
        self.xt = xt if xt is not None else ticks(*xdom)
        if yt is None and logy:
            lo_, hi_ = math.ceil(math.log10(ydom[0])), math.floor(math.log10(ydom[1]))
            every = 1 if hi_ - lo_ <= 7 else (2 if hi_ - lo_ <= 12 else 3)
            yt = [10.0 ** e for e in range(hi_, lo_ - 1, -every)]
        self.yt = yt if yt is not None else ticks(*ydom)
        self.digits, self.xunit, self.yunit, self.xname, self.w, self.h = digits, xunit, yunit, xname, w, h
        self.x0, self.x1, self.yb, self.yt_px = ML, w - MR, h - MB, MT
        self.body, self.front, self.series, self.clip = [], [], [], uid('clip')

    def X(self, x):
        if self.logx:
            a, b = math.log10(self.xdom[0]), math.log10(self.xdom[1])
            return self.x0 + (self.x1 - self.x0) * (math.log10(max(x, 1e-300)) - a) / (b - a)
        return self.x0 + (self.x1 - self.x0) * (x - self.xdom[0]) / (self.xdom[1] - self.xdom[0])

    def Y(self, y):
        if self.logy:
            a, b = math.log10(self.ydom[0]), math.log10(self.ydom[1])
            t = (math.log10(max(y, 1e-300)) - a) / (b - a)
        else:
            t = (y - self.ydom[0]) / (self.ydom[1] - self.ydom[0])
        return self.yb + (self.yt_px - self.yb) * t

    def record(self, label, cls, x, y):
        self.series.append(dict(label=label, cls=cls, x=[float(v) for v in x], y=[float(v) for v in y]))

    def line(self, x, y, cls, label, width=None, opacity=None, hover=True, dots=False):
        pts = ' '.join(f'{self.X(a):.2f},{self.Y(b):.2f}' for a, b in zip(x, y))
        style = ''
        if width:
            style += f'stroke-width:{width};'
        if opacity:
            style += f'stroke-opacity:{opacity};'
        self.body.append(f'<polyline class="ln {cls}" points="{pts}"' + (f' style="{style}"' if style else '') + '/>')
        if dots:
            self.body.extend(f'<circle class="dot {cls}f" cx="{self.X(a):.2f}" cy="{self.Y(b):.2f}" r="4"/>'
                             for a, b in zip(x, y))
        if hover:
            self.record(label, cls, x, y)

    def segments(self, x, y, cls, label, size=4, hover=True):
        """One polyline a strip through its nodes, with a gap at each boundary, where the section jumps."""
        for i in range(0, len(x), size):
            self.line(x[i:i + size], y[i:i + size], cls, label, hover=False)
        if hover:
            self.record(label, cls, x, y)

    def steps(self, values, cls, label, width=None, opacity=None, hover=True):
        d = f'M{self.X(EDGES[0]):.2f},{self.Y(values[0]):.2f}'
        for k, v in enumerate(values):
            if k:
                d += f'V{self.Y(v):.2f}'
            d += f'H{self.X(EDGES[k + 1]):.2f}'
        style = ''
        if width:
            style += f'stroke-width:{width};'
        if opacity:
            style += f'stroke-opacity:{opacity};'
        self.body.append(f'<path class="ln {cls}" d="{d}"' + (f' style="{style}"' if style else '') + '/>')
        if hover:
            self.record(label, cls, CENTRES, values)

    def bound(self, y, text, left=False):
        self.body.append(f'<line class="bound" x1="{self.x0}" x2="{self.x1}" y1="{self.Y(y):.2f}" y2="{self.Y(y):.2f}"/>')
        if left:
            self.body.append(f'<text class="btext" x="{self.x0 + 2}" y="{self.Y(y) - 4:.2f}">{esc(text)}</text>')
        else:
            self.body.append(f'<text class="btext" x="{self.x1 - 2}" y="{self.Y(y) - 4:.2f}" text-anchor="end">{esc(text)}</text>')

    def bars(self, groups, series, labels, tips):
        """Grouped bars: groups along x at integer positions, one bar per series, 4px rounded data-end."""
        n = len(series)
        slot = (self.X(1) - self.X(0))
        bw = min(24.0, (slot - 4) / n - 2)
        for gi, g in enumerate(groups):
            for si, (vals, cls) in enumerate(series):
                v = vals[gi]
                cx = self.X(g) - (n * (bw + 2) - 2) / 2 + si * (bw + 2)
                top, base = self.Y(v), self.Y(self.ydom[0])
                r = min(4.0, bw / 2, base - top)
                d = (f'M{cx:.2f},{base:.2f}V{top + r:.2f}Q{cx:.2f},{top:.2f} {cx + r:.2f},{top:.2f}'
                     f'H{cx + bw - r:.2f}Q{cx + bw:.2f},{top:.2f} {cx + bw:.2f},{top + r:.2f}V{base:.2f}Z')
                self.body.append(f'<path class="bar {cls}f" d="{d}" tabindex="0" data-tip="{esc(tips[si][gi])}"/>')

    def svg(self, aria):
        g = []
        for y in self.yt:
            if self.ydom[0] <= y <= self.ydom[1]:
                py = self.Y(y)
                g.append(f'<line class="grid" x1="{self.x0}" x2="{self.x1}" y1="{py:.2f}" y2="{py:.2f}"/>')
                lab = (f'10<tspan baseline-shift="super" font-size="8">{int(round(math.log10(y)))}</tspan>'
                       if self.logy else esc(tick_text(y)))
                g.append(f'<text class="tick" x="{self.x0 - 6}" y="{py + 3.5:.2f}" text-anchor="end">{lab}</text>')
        for x in self.xt:
            if self.xdom[0] - 1e-9 <= x <= self.xdom[1] + 1e-9:
                px = self.X(x)
                g.append(f'<line class="axis" x1="{px:.2f}" x2="{px:.2f}" y1="{self.yb}" y2="{self.yb + 4}"/>')
                e_ = math.log10(x) if (self.logx and x > 0) else None
                lab = (f'10<tspan baseline-shift="super" font-size="8">{int(round(e_))}</tspan>'
                       if e_ is not None and abs(e_ - round(e_)) < 1e-9 and abs(e_) >= 4 else esc(tick_text(x)))
                g.append(f'<text class="tick" x="{px:.2f}" y="{self.yb + 15}" text-anchor="middle">{lab}</text>')
        g.append(f'<line class="axis" x1="{self.x0}" x2="{self.x1}" y1="{self.yb}" y2="{self.yb}"/>')
        g.append(f'<text class="alabel" x="{(self.x0 + self.x1) / 2:.1f}" y="{self.h - 6}" text-anchor="middle">{self.xlabel}</text>')
        g.append(f'<text class="alabel" transform="translate(13,{(self.yb + self.yt_px) / 2:.1f}) rotate(-90)" '
                 f'text-anchor="middle">{self.ylabel}</text>')
        clip = (f'<clipPath id="{self.clip}"><rect x="{self.x0}" y="{self.yt_px - 4}" width="{self.x1 - self.x0}" '
                f'height="{self.yb - self.yt_px + 8}"/></clipPath>')
        data = dict(x0=self.x0, x1=self.x1, xd=self.xdom, digits=self.digits, xunit=self.xunit, yunit=self.yunit,
                    xname=self.xname, series=self.series)
        if self.logx:
            data['logx'] = True
        svg = (f'<svg class="chart" viewBox="0 0 {self.w} {self.h}" role="img" aria-label="{esc(aria)}"'
               + (' tabindex="0"' if self.series else '') + f'><defs>{clip}</defs>' + ''.join(g)
               + f'<g clip-path="url(#{self.clip})">' + ''.join(self.body) + '</g>' + ''.join(self.front)
               + f'<line class="xh" x1="0" x2="0" y1="{self.yt_px}" y2="{self.yb}" visibility="hidden"/></svg>')
        js = json.dumps(data, separators=(',', ':')).replace('</', '<\\/')
        return (f'<div class="panel"><div class="ptitle">{self.title}</div>{svg}'
                f'<script type="application/json" class="pdata">{js}</script></div>')


def legend(items):
    out = []
    for cls, text, kind in items:
        if kind == 'line':
            key = f'<svg class="lk" viewBox="0 0 22 10" aria-hidden="true"><line class="ln {cls}" x1="1" x2="21" y1="5" y2="5"/></svg>'
        elif kind == 'faint':
            key = (f'<svg class="lk" viewBox="0 0 22 10" aria-hidden="true"><line class="ln {cls}" x1="1" x2="21" y1="5" '
                   f'y2="5" style="stroke-opacity:0.35"/></svg>')
        elif kind == 'bound':
            key = '<svg class="lk" viewBox="0 0 22 10" aria-hidden="true"><line class="bound" x1="1" x2="21" y1="5" y2="5"/></svg>'
        elif kind == 'face':
            key = '<svg class="lk" viewBox="0 0 22 10" aria-hidden="true"><circle class="face s0" cx="11" cy="5" r="3.6"/></svg>'
        elif kind == 'dot':
            key = f'<svg class="lk" viewBox="0 0 22 10" aria-hidden="true"><circle class="dot {cls}f" cx="11" cy="5" r="4"/></svg>'
        else:
            key = f'<svg class="lk" viewBox="0 0 22 10" aria-hidden="true"><rect class="{cls}f" x="5" y="0" width="12" height="10" rx="2"/></svg>'
        out.append(f'<span class="key">{key}<span>{text}</span></span>')
    return '<div class="legend">' + ''.join(out) + '</div>'


def table(caption, head, rows):
    h = ''.join(f'<th>{c}</th>' for c in head)
    b = ''.join('<tr>' + ''.join(f'<td>{c}</td>' for c in r) + '</tr>' for r in rows)
    return (f'<details class="tv"><summary>Table view</summary><div class="scroll"><table><caption>{caption}</caption>'
            f'<thead><tr>{h}</tr></thead><tbody>{b}</tbody></table></div></details>')


def figure(fid, caption, panels, leg='', tab='', cols='two', note=''):
    return (f'<figure class="fig" id="{fid}"><figcaption>{caption}</figcaption>{leg}'
            f'<div class="panels {cols}">' + ''.join(panels) + f'</div>{note}{tab}</figure>')


def write(name, text):
    open(os.path.join(OUT, name + '.html'), 'w').write(text)


g = D['designs']
r = np.array(g['initial']['r'])

# ---------------------------------------------------------------- the failure index along the span
ymax = 1.15
p1 = Panel('Whole span', 'radius r, m', 'failure index', (0.4, 2.0), (0.0, ymax), xt=[0.44, 0.8, 1.2, 1.6, 2.0],
           digits=4, xunit=' m', xname='r')
p2 = Panel('The root, to r = 0.75 m', 'radius r, m', 'failure index', (0.44, 0.75), (0.0, ymax),
           xt=[0.44, 0.5, 0.6, 0.7], digits=4, xunit=' m', xname='r')
for p in (p1, p2):
    p.bound(1.0, 'bound')
    for n in NAMES:
        p.segments(g[n]['r'], g[n]['failure'], CLS[n], PLAIN[n])
for p in (p1, p2):
    for n in NAMES:
        v = g[n]['root_face']['index']
        p.front.append(f'<circle class="face {CLS[n]}" cx="{p.X(0.44):.2f}" cy="{p.Y(v):.2f}" r="4.5" tabindex="0" '
                       f'data-tip="{v:.4f}|{PLAIN[n]}, the spline at the root face, r = 0.44 m, where no node lies"/>')
fig = figure('fig-stress',
             '<b>Figure 1.</b> The failure index along the span, the largest of the six points of each section at '
             'each of the program\'s 128 nodes, for the uniform blade and the two optima. One is the bound, the von '
             'Mises stress at a quarter of the yield, 87.5 MPa. Each line is drawn one strip at a time through the strip\'s '
             'four nodes. The open circles are the stored spline at the root face, r = 0.44 m, where the program has no node.',
             [p1.svg('Failure index against radius over the whole span for three blades'),
              p2.svg('Failure index against radius near the root for three blades')],
             legend([(CLS[n], LABEL[n], 'line') for n in NAMES] + [('', 'bound', 'bound'), ('', 'root face', 'face')]),
             table('The failure index at the first node of each strip',
                   ['strip', 'r, m'] + [LABEL[n] for n in NAMES],
                   [[k + 1, f'{r[4 * k]:.4f}'] + [f'{g[n]["failure"][4 * k]:.4f}' for n in NAMES] for k in range(32)]))
write('fig_stress', fig)

# ---------------------------------------------------------------- the planform coloured by the failure index
def bin_of(v):
    return 'qx' if v > 1.0 else f'q{min(int(v * 7), 6)}'


def planform(n):
    d = g[n]
    x, c = np.array(d['x']), np.array(d['c'])
    bands = np.array(d['bands'])
    PW, PH, L0, R0 = 760, 132, 46, 14
    sx = (PW - L0 - R0) / 1.56
    sy = sx                                           # chord to the scale of the span
    mid = 12 + 0.20 * sy / 2
    cells = []
    for k in range(32):
        for j in range(4):
            i = 4 * k + j
            a = (x[i - 1] + x[i]) / 2 if j else k * STRIP
            b = (x[i] + x[i + 1]) / 2 if j < 3 else (k + 1) * STRIP
            xa, xb = L0 + a * sx, L0 + b * sx
            ch = c[k] * sy
            for bi, (y0, label) in enumerate(((-ch / 2, 'edge at +c/2'), (-ch / 6, 'middle of the chord'),
                                              (ch / 6, 'edge at −c/2'))):
                v = bands[bi][i]
                tip = f'{v:.4f}|failure index, {label}, r = {ROOT + x[i]:.4f} m, strip {k + 1}'
                cells.append(f'<rect class="{bin_of(v)}" x="{xa:.2f}" y="{mid + y0:.2f}" width="{xb - xa + 0.3:.2f}" '
                             f'height="{ch / 3 + 0.3:.2f}" data-tip="{esc(tip)}"/>')
    outline = ' '.join(f'{L0 + k * STRIP * sx:.2f},{mid - c[min(k, 31)] * sy / 2:.2f} '
                       f'{L0 + (k + 1) * STRIP * sx:.2f},{mid - c[k] * sy / 2:.2f}' for k in range(32))
    lower = ' '.join(f'{L0 + (k + 1) * STRIP * sx:.2f},{mid + c[k] * sy / 2:.2f} '
                     f'{L0 + k * STRIP * sx:.2f},{mid + c[k] * sy / 2:.2f}' for k in reversed(range(32)))
    axis = [f'<line class="axis" x1="{L0}" x2="{PW - R0}" y1="{PH - 24}" y2="{PH - 24}"/>']
    for rr in (0.44, 0.8, 1.2, 1.6, 2.0):
        px = L0 + (rr - ROOT) * sx
        axis.append(f'<line class="axis" x1="{px:.2f}" x2="{px:.2f}" y1="{PH - 24}" y2="{PH - 20}"/>')
        axis.append(f'<text class="tick" x="{px:.2f}" y="{PH - 7}" text-anchor="middle">{rr:g} m</text>')
    peak = max(range(len(d['failure'])), key=lambda i: d['failure'][i])
    return (f'<div class="planform"><div class="ptitle">{LABEL[n]}, largest index {d["failure"][peak]:.3f}</div>'
            f'<div class="scroll"><svg class="chart wide" viewBox="0 0 {PW} {PH}" role="img" '
            f'aria-label="{esc("Planform of the " + PLAIN[n] + " coloured by failure index")}">'
            + ''.join(cells) + f'<polygon class="outline {CLS[n]}" points="{outline} {lower}"/>' + ''.join(axis)
            + '</svg></div></div>')


scale = ''.join(f'<span class="key"><svg class="lk" viewBox="0 0 22 10" aria-hidden="true"><rect class="q{k}" x="3" y="0" '
                f'width="16" height="10" rx="2"/></svg>{k / 7:.2f} to {(k + 1) / 7:.2f}</span>' for k in range(7))
scale += ('<span class="key"><svg class="lk" viewBox="0 0 22 10" aria-hidden="true"><rect class="qx" x="3" y="0" width="16" '
          'height="10" rx="2"/></svg>▲ above the bound</span>')
fig = (f'<figure class="fig" id="fig-planform"><figcaption><b>Figure 2.</b> Each blade from above, chord and span to one '
       f'scale. Every node of the span is a band of the chord: the upper third shows the larger index of the two corners '
       f'at y = +c/2, the middle third the middles of the long sides, the lower third the corners at y = −c/2. '
       f'Nothing is interpolated between nodes.</figcaption><div class="legend scale">{scale}</div>'
       + ''.join(planform(n) for n in NAMES)
       + table('The failure index at the three chordwise positions, first node of each strip',
               ['strip', 'r, m'] + [f'{PLAIN[n]}: +c/2, middle, −c/2' for n in NAMES],
               [[k + 1, f'{r[4 * k]:.4f}'] + [', '.join(f'{g[n]["bands"][b][4 * k]:.3f}' for b in range(3)) for n in NAMES]
                for k in range(32)]) + '</figure>')
write('fig_planform', fig)

# ---------------------------------------------------------------- the blade in the assembly, rendered by ParaView
MARKS = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'img', 'labels.json')
TAGS = dict(full=[('b0_mid', 0.0, 9.0, 'blade 0, flexible'), ('b90_mid', 2.0, -9.0, 'rigid, 90°'),
                  ('b180_mid', 0.0, -9.5, 'rigid, 180°'), ('b270_mid', -10.0, -10.0, 'rigid, 270°')],
            root=[('root', 0.0, 11.0, 'root face, r = 0.44 m')])
ALT = dict(full='The rotor assembly from above at 360 degrees with blade 0, the {}, coloured by the failure index',
           root='The root of blade 0, the {}, from below, coloured by the failure index')


def render(n, view, marks):
    m = marks[f'{n}_{view}']
    w, h = m['size']
    tags = ''.join(f'<span class="tag" style="left:{m[k][0] + dx:.2f}%;top:{m[k][1] + dy:.2f}%">{text}</span>'
                   for k, dx, dy, text in TAGS[view])
    alt = esc(ALT[view].format(PLAIN[n]))
    return ''.join(f'<img class="{c}" src="img/rotor_{n}_{view}_{mode}.png" width="{w}" height="{h}" alt="{alt}">'
                   for c, mode in (('lt', 'light'), ('dk', 'dark'))) + tags


if os.path.exists(MARKS):
    marks = json.load(open(MARKS))
    buttons = ''.join(f'<button type="button" data-show="{n}" aria-pressed="{"true" if n == "physical" else "false"}">'
                      f'{LABEL[n][0].upper() + LABEL[n][1:]}</button>' for n in NAMES)
    fulls = ''.join(f'<div class="render full" data-design="{n}"{"" if n == "physical" else " hidden"}>'
                    f'{render(n, "full", marks)}</div>' for n in NAMES)
    roots = ''.join(f'<div class="panel"><div class="ptitle">{LABEL[n][0].upper() + LABEL[n][1:]}: '
                    f'{max(g[n]["failure"]):.3f} at the first node, {g[n]["root_face"]["index"]:.3f} at the root face</div>'
                    f'<div class="render root">{render(n, "root", marks)}</div></div>' for n in NAMES)
    fig = (f'<figure class="fig bleed" id="fig-assembly"><figcaption><b>Figure 2b.</b> The flexible blade in the rotor\'s '
           f'assembly at 360°, the last instant of the revolution, as in Fig. 14 of the 2019 AIAA Journal paper on this hub. '
           f'The hub is the TACS case\'s surface meshes, each body placed by the program\'s record of its position and '
           f'orientation, and the rigid blades are the program\'s boxes, the uniform blade\'s 12.1 cm by 2 cm in every '
           f'design. Blade 0 is its section swept along each strip, '
           f'moved by the computed deflection at true scale, and drawn flat, since its pitch and twist enter only the air '
           f'loads. Its colour is the failure index on the scale of Figure 2, interpolated linearly between the nodes of a '
           f'strip and given the nearest node\'s value toward a strip\'s edges, so that no colour exceeds a value at the '
           f'nodes. From above the blade shows its upper face, where flap bending opposes the tension. The close views look '
           f'from below at the lower face, where the largest index lies; the red at the root of the physical optimum covers '
           f'its first node\'s lower face from the corner y = +c/2, at {g["physical"]["bands"][0][0]:.3f}, past the '
           f'middle, at {g["physical"]["bands"][1][0]:.3f}. The 2019 figure coloured the ratio of the von Mises stress '
           f'to the design stress, the square root of this index.'
           f'</figcaption><div class="seg" role="group" aria-label="Design of blade 0 shown in the assembly">{buttons}'
           f'</div>{fulls}<div class="legend scale">{scale}</div><div class="roots">{roots}</div>'
           '<script>(function () { var fig = document.getElementById("fig-assembly"); if (!fig) return;'
           ' var bs = fig.querySelectorAll(".seg button"), vs = fig.querySelectorAll(".render.full");'
           ' bs.forEach(function (b) { b.addEventListener("click", function () {'
           ' bs.forEach(function (o) { o.setAttribute("aria-pressed", o === b ? "true" : "false"); });'
           ' vs.forEach(function (v) { v.hidden = v.getAttribute("data-design") !== b.getAttribute("data-show"); }); }); });'
           ' })();</script></figure>')
    write('fig_assembly', fig)

# ---------------------------------------------------------------- the parts of the axial stress
parts = [('membrane', 'Tension at the centroid'), ('flap', 'Flap bending'), ('lag', 'Lag bending'),
         ('axial', 'Axial stress E E<sub>11</sub>, all parts')]
panels = []
for key, title in parts:
    lo = min(min(g[n]['stress_parts'][key]) for n in NAMES)
    hi = max(max(g[n]['stress_parts'][key]) for n in NAMES)
    lo, hi = min(0.0, lo * 1.08), hi * 1.08 if hi > 0 else 1.0
    p = Panel(title, 'radius r, m', 'stress, MPa', (0.4, 2.0), (lo, hi), xt=[0.44, 0.8, 1.2, 1.6, 2.0], digits=4,
              xunit=' m', yunit=' MPa', xname='r')
    for n in NAMES:
        p.segments(g[n]['r'], g[n]['stress_parts'][key], CLS[n], PLAIN[n])
    panels.append(p.svg(f'{title} against radius for three blades'))
fig = figure('fig-parts',
             '<b>Figure 3.</b> The parts of the axial stress at the section point of the largest index, node by node: '
             'the tension at the centroid, E E<sub>11</sub> at y = z = 0 with Green\'s quadratic terms, the flap bending '
             '−E z w<sub>xx</sub>, the lag bending −E y v<sub>xx</sub>, and the whole of E E<sub>11</sub> at the section '
             'point. The shear of the twist reaches at most 0.20 MPa and its warping 0.08 MPa, so neither is drawn. Each '
             'line is drawn one strip at a time through its four nodes, since the section jumps at every boundary.',
             panels, legend([(CLS[n], LABEL[n], 'line') for n in NAMES]),
             table('The parts of the axial stress at the first node, MPa',
                   ['blade', 'tension at the centroid', 'flap', 'lag', 'warping', 'E E11', 'shear'],
                   [[LABEL[n]] + [f'{g[n]["stress_parts"][k][0]:.3f}' for k in
                                  ('membrane', 'flap', 'lag', 'warping', 'axial', 'shear')] for n in NAMES]))
write('fig_parts', fig)

# ---------------------------------------------------------------- the designs and the air along the span
panels = []
pc = Panel('Chord', 'radius r, m', 'chord, cm', (0.4, 2.0), (0.0, 21.0), xt=[0.44, 0.8, 1.2, 1.6, 2.0], digits=3,
           xunit=' m', yunit=' cm', xname='r')
ph = Panel('Thickness', 'radius r, m', 'thickness, cm', (0.4, 2.0), (0.0, 2.2), xt=[0.44, 0.8, 1.2, 1.6, 2.0],
           digits=3, xunit=' m', yunit=' cm', xname='r')
for n in NAMES:
    pc.steps([100 * v for v in g[n]['c']], CLS[n], PLAIN[n])
    ph.steps([100 * v for v in g[n]['h']], CLS[n], PLAIN[n])
ph.body.append(f'<text class="btext" x="{ph.X(1.2):.1f}" y="{ph.Y(1.0) - 6:.1f}" text-anchor="middle">both optima, 1 cm</text>')
ph.body.append(f'<text class="btext" x="{ph.X(1.2):.1f}" y="{ph.Y(2.0) + 14:.1f}" text-anchor="middle">uniform blade, 2 cm</text>')
panels += [pc.svg('Chord of each strip for three blades'), ph.svg('Thickness of each strip for three blades')]
for key, title, ylab, scale_, unit, dg in (('L', 'Lift per unit span', 'L′, N/m', 1.0, ' N/m', 4),
                                           ('alpha_deg', 'Angle of attack', 'α, degrees', 1.0, '°', 3),
                                           ('lam', 'Inflow ratio', 'λ', 1.0, '', 4),
                                           ('power_density', 'Power per unit span', 'power, kW/m', 1e-3, ' kW/m', 4)):
    vals = {n: [scale_ * v for v in g[n]['dense'][key]] for n in NAMES}
    hi = max(max(v) for v in vals.values()) * 1.08
    p = Panel(title, 'radius r, m', ylab, (0.4, 2.0), (0.0, hi), xt=[0.44, 0.8, 1.2, 1.6, 2.0], digits=dg,
              xunit=' m', yunit=unit, xname='r')
    for n in NAMES:
        p.line(g[n]['dense']['r'], vals[n], CLS[n], PLAIN[n])
    panels.append(p.svg(f'{title} against radius for three blades'))
fig = figure('fig-air',
             '<b>Figure 4.</b> The designs and the air. Chord and thickness strip by strip, and the hover blade-element '
             'loads: lift, angle of attack, inflow and power per unit span, drawn strip by strip from the same formulas '
             'with each strip\'s chord, so that each jump at a boundary is a vertical step. At the program\'s nodes the '
             'integrals of the lift and of the power equal its thrust and power to 15 digits.',
             panels, legend([(CLS[n], LABEL[n], 'line') for n in NAMES]),
             table('Chord and thickness of each strip, cm', ['strip', 'r, m'] +
                   [f'{PLAIN[n]}: chord, thickness' for n in NAMES],
                   [[k + 1, f'{CENTRES[k]:.4f}'] + [f'{100 * g[n]["c"][k]:.2f}, {100 * g[n]["h"][k]:.3f}' for n in NAMES]
                    for k in range(32)]))
write('fig_air', fig)

# ---------------------------------------------------------------- the optimization histories
hs = D['histories']
RUNS = ['power', 'physical']
panels = []
pj = Panel('Objective, relative to the uniform blade', 'design iterate', 'J / J₁', (1, 60), (0.92, 1.005),
           xt=[1, 10, 20, 30, 40, 50, 59], digits=6, xname='iterate')
ps = Panel('Stationarity |dJ/ds + Aᵀμ|', 'design iterate', 'stationarity', (1, 60), (1e-6, 1e1), logy=True,
           xt=[1, 10, 20, 30, 40, 50, 59], digits=4, xname='iterate')
pk = Panel('Smooth maximum of the failure index', 'design iterate', 'ks', (1, 60), (0.5, 1.3),
           xt=[1, 10, 20, 30, 40, 50, 59], digits=6, xname='iterate')
pt = Panel('Thrust of the blade', 'design iterate', 'thrust, N', (1, 60), (883.5, 887.0),
           xt=[1, 10, 20, 30, 40, 50, 59], digits=7, yunit=' N', xname='iterate')
pk.bound(1.0, 'bound')
pt.bound(hs['power']['thrust_least'], 'least thrust, 886 N')
for n in RUNS:
    its = hs[n]['iterates']
    k = [i['k'] for i in its]
    pj.line(k, [i['J'] / its[0]['J'] for i in its], CLS[n], PLAIN[n])
    ps.line(k, [i['stationarity'] for i in its], CLS[n], PLAIN[n])
    pk.line(k, [i['ks'] for i in its], CLS[n], PLAIN[n])
    pt.line(k, [hs[n]['thrust_least'] * (1 - i['shortfall']) for i in its], CLS[n], PLAIN[n])
for n in RUNS:
    tol = hs[n]['end']['tolerance']
    ps.body.append(f'<line class="bound {CLS[n]}" x1="{ps.x0}" x2="{ps.x1}" y1="{ps.Y(tol):.2f}" y2="{ps.Y(tol):.2f}"/>')
panels = [pj.svg('Objective relative to its first value by design iterate, two runs'),
          ps.svg('Stationarity by design iterate on a log scale, two runs'),
          pk.svg('Smooth maximum of the failure index by design iterate, two runs'),
          pt.svg('Thrust by design iterate, two runs')]
rows = []
for n in RUNS:
    for i in hs[n]['iterates']:
        rows.append([PLAIN[n], i['k'], f'{i["J"] / hs[n]["t_rev"]:.6f}', f'{i["stationarity"]:.4e}', f'{i["ks"]:.6f}',
                     f'{hs[n]["thrust_least"] * (1 - i["shortfall"]):.6f}', f'{i["mu_ks"]:.4e}', f'{i["mu_thrust"]:.4f}'])
fig = figure('fig-history',
             '<b>Figure 5.</b> The two design iterations from the uniform blade. The objective is the mean of the mass '
             'plus r<sub>P</sub> times the power over the revolution; the thin lines in the stationarity panel are each '
             'run\'s tolerance, 6.5×10<sup>−5</sup> and 8.6×10<sup>−6</sup>.',
             panels, legend([(CLS[n], LABEL[n], 'line') for n in RUNS] + [('', 'bound', 'bound')]),
             table('Every design iterate', ['run', 'iterate', 'J / T_rev, kg', 'stationarity', 'ks', 'thrust, N',
                                            'μ_ks', 'μ_thrust'], rows))
write('fig_history', fig)

# ---------------------------------------------------------------- the design by iterate
panels = []
for n in RUNS:
    its = hs[n]['iterates']
    last = its[-1]['k']
    picks = [k for k in (2, 3, 5, 10, 20, 30, 40) if k < last]
    for key, title, unit, hi in (('c', 'chord', 'cm', 21.0), ('h', 'thickness', 'cm', 2.2)):
        p = Panel(f'Optimum, r<sub>P</sub> = {D["designs"][n]["power_rate"]:g} kg/W: {title} by iterate', 'radius r, m', f'{title}, {unit}', (0.4, 2.0),
                  (0.0, hi), xt=[0.44, 0.8, 1.2, 1.6, 2.0], digits=3, xunit=' m', yunit=' cm', xname='r')
        p.steps([100 * v for v in its[0][key]], 's0', 'iterate 1, uniform')
        for j, k in enumerate(picks):
            p.steps([100 * v for v in its[k - 1][key]], CLS[n], f'iterate {k}', opacity=0.18 + 0.5 * j / max(1, len(picks) - 1))
        p.steps([100 * v for v in its[-1][key]], CLS[n], f'iterate {last}, final', width=2.5)
        panels.append(p.svg(f'{title} of each strip at selected iterates of the {PLAIN[n]} run'))
fig = figure('fig-evolution',
             '<b>Figure 6.</b> The design on its way. Each panel shows the uniform start, a few intermediate iterates in '
             'the run\'s colour, lighter when earlier, and the final iterate in full.',
             panels, legend([('s0', 'iterate 1, the uniform blade', 'line'), ('s1', 'intermediate iterates, r<sub>P</sub> 0.05', 'faint'),
                             ('s2', 'intermediate iterates, r<sub>P</sub> 0.005', 'faint'), ('s1', 'final, r<sub>P</sub> 0.05', 'line'),
                             ('s2', 'final, r<sub>P</sub> 0.005', 'line')]),
             table('Chord and thickness of the root and tip strips by iterate, cm', ['run', 'iterate', 'root chord',
                                                                                     'tip chord', 'root thickness', 'tip thickness'],
                   [[PLAIN[n], i['k'], f'{100 * i["c"][0]:.3f}', f'{100 * i["c"][-1]:.3f}', f'{100 * i["h"][0]:.4f}',
                     f'{100 * i["h"][-1]:.4f}'] for n in RUNS for i in hs[n]['iterates']]))
write('fig_evolution', fig)

# ---------------------------------------------------------------- the march
M = D['marches']
first = M['physical']['first']                      # the march at the uniform blade, the first iterate's
lasts = {'initial': first, 'power': M['power']['last'], 'physical': M['physical']['last']}


def block_name(b):
    if b['kind'] == 'dirk':
        return 'the first instant alone (DIRK)'
    order = 'BDF(1)' if b['history'] == 1 else 'BDF(2)'
    return f'{order}, instants {b["first"]} to {b["last"]}'


blocks = list(range(1, len(first) + 1))
pb = Panel('Newton steps in each block of the march', 'block', 'Newton steps', (0.4, len(first) + 0.6), (0, 18.5),
           xt=[1, 2, 3, 5, 7, 9, 11, 13], digits=3, xname='block')
pb.bars(blocks, [([b['steps'] for b in lasts[n]], CLS[n]) for n in NAMES], NAMES,
        [[f'{b["steps"]} steps|{PLAIN[n]}, block {i + 1}, {block_name(b)}, {b["rows"]} rows' for i, b in
          enumerate(lasts[n])] for n in NAMES])
pr = Panel('Residual of the first block, the first instant', 'Newton step', '|F| / |F₀|', (0, 18), (1e-13, 3.0),
           logy=True, xt=[0, 3, 6, 9, 12, 15, 18], digits=3, xname='step')
pq = Panel('Residual of the last block, BDF(2)', 'Newton step', '|F| / |F₀|', (0, 18), (1e-13, 3.0),
           logy=True, xt=[0, 3, 6, 9, 12, 15, 18], digits=3, xname='step')
for n in NAMES:
    for p, b in ((pr, lasts[n][0]), (pq, lasts[n][-1])):
        F = b['F']
        p.line(list(range(len(F))), [f / F[0] for f in F], CLS[n], PLAIN[n], dots=False)
pn = Panel('Newton steps in each march, by design iterate', 'design iterate', 'Newton steps', (1, 60), (110, 130),
           xt=[1, 10, 20, 30, 40, 50, 59], digits=4, xname='iterate')
for n in RUNS:
    ms = hs[n]['marches']
    pn.line([m['iterate'] for m in ms], [m['steps'] for m in ms], CLS[n], PLAIN[n])
pw = Panel('Flap deflection of the tip over the revolution', 'azimuth, degrees', 'w at the tip, cm', (0, 360), (0, 2.4),
           xt=[0, 90, 180, 270, 360], digits=6, xunit='°', yunit=' cm', xname='azimuth')
for n in NAMES:
    m = g[n]['march']
    pw.line(m['angle'], [100 * v for v in m['tip_w']], CLS[n], PLAIN[n], dots=True)
pw.body.append(f'<text class="btext" x="{pw.X(180):.1f}" y="{pw.Y(2.04) - 9:.1f}" text-anchor="middle">both optima, 2.03 and 2.04 cm</text>')
pw.body.append(f'<text class="btext" x="{pw.X(180):.1f}" y="{pw.Y(0.888) - 9:.1f}" text-anchor="middle">uniform blade, 0.89 cm</text>')
panels = [pb.svg('Newton steps in each of the 13 blocks of the march at three designs'),
          pn.svg('Newton steps per march by design iterate, two runs'),
          pr.svg('Residual history of the first block at three designs'),
          pq.svg('Residual history of the last block at three designs'),
          pw.svg('Flap deflection of the blade tip over the revolution, three blades')]
rows = [[PLAIN[n], i + 1, block_name(b), b['rows'], b['nonzeros'], b['steps'], b['factorised'], f'{b["F"][-1] / b["F"][0]:.2e}']
        for n in NAMES for i, b in enumerate(lasts[n])]
fig = figure('fig-march',
             '<b>Figure 7.</b> The march of one revolution, 12 steps, at the uniform blade and at each optimum. The first '
             'block solves the first instant alone and finds the spinning, loaded blade; BDF(1) and then BDF(2) advance it '
             'through the revolution. The tip does not move.',
             panels, legend([(CLS[n], LABEL[n], 'line') for n in NAMES]),
             table('Each block of the march at three designs', ['blade', 'block', 'scheme and instants', 'rows', 'nonzeros',
                                                               'Newton steps', 'factorizations', 'final |F|/|F0|'], rows))
write('fig_march', fig)

# ---------------------------------------------------------------- the derivative check, when the run has finished
sens = D.get('sensitivity')
if sens:
    rel = [abs(s_['expansion'] - s_['reverse']) / max(abs(s_['reverse']), 1e-300) for s_ in sens]
    k_all = list(range(1, 33))

    def sci(x):
        m, e = f'{x:.1e}'.split('e')
        return f'{m}×10<sup>{"−" if int(e) < 0 else ""}{abs(int(e))}</sup>'

    def strips(title, ylab, part, ydom, unit):
        """The derivative along one coordinate of each strip; the root strip's, far larger, marked at the panel's edge."""
        p = Panel(title, 'strip', ylab, (0.5, 32.5), ydom, xt=[1, 8, 16, 24, 32], digits=8, yunit=unit, xname='strip')
        p.bound(0.0, '')
        p.line(k_all[1:], [s_['reverse'] for s_ in part[1:]], 's0', 'reverse sweep')
        p.line(k_all[1:], [s_['expansion'] for s_ in part[1:]], 's0', 'expansion', dots=True, width=0.01)
        r0 = part[0]['reverse']
        y_edge = p.yb - 2 if r0 < ydom[0] else p.yt_px + 2
        tip = f'{r0:.6f}{unit}|reverse sweep, strip 1; expansion {part[0]["expansion"]:.6f}'
        p.front.append(f'<path class="s0f" d="M{p.X(1) - 5:.1f},{y_edge - 9:.1f} L{p.X(1) + 5:.1f},{y_edge - 9:.1f} '
                       f'L{p.X(1):.1f},{y_edge:.1f} Z" tabindex="0" data-tip="{esc(tip)}"/>')
        p.front.append(f'<text class="btext" x="{p.X(1) + 9:.1f}" y="{y_edge - 2:.1f}">strip 1: '
                       f'{r0:.2f}'.replace('-', '−') + ' per m, off the scale</text>')
        return p

    ph_ = strips('Along the thickness of each strip', 'dks/dh, per m', sens[:32], (-2.0, 18.0), ' /m')
    pc_ = strips('Along the chord of each strip', 'dks/dc, per m', sens[32:], (-0.1, 0.9), ' /m')
    pd = Panel('Relative difference of the two', 'coordinate: thickness 1 to 32, chord 33 to 64',
               '|expansion − reverse| / |reverse|', (0.5, 64.5), (1e-16, 1e-6), logy=True, xt=[1, 16, 32, 48, 64],
               digits=3, xname='coordinate')
    pd.body.append(f'<line class="bound" x1="{pd.X(32.5):.2f}" x2="{pd.X(32.5):.2f}" y1="{pd.yt_px}" y2="{pd.yb}"/>')
    pd.line(list(range(1, 65)), [max(v, 1e-16) for v in rel], 's0', 'relative difference', dots=True, width=0.01)
    fig = figure('fig-derivatives',
                 f'<b>Figure 8.</b> The derivatives of the smooth maximum of the failure index at the uniform blade along each '
                 f'of the 64 coordinates, by the expansion of the march (dots) and by its reverse sweep (line). The root '
                 f'strip\'s derivatives, far larger than the others and negative, are marked at the edge of each panel. Below, '
                 f'their relative difference: at most {sci(max(rel))}, along {sens[int(np.argmax(rel))]["coordinate"]}, and '
                 f'{sci(float(np.median(rel)))} at the median.',
                 [ph_.svg('Derivative along thickness by two methods'), pc_.svg('Derivative along chord by two methods'),
                  pd.svg('Relative difference between the two methods for each coordinate')],
                 legend([('s0', 'reverse sweep', 'line'), ('s0', 'expansion', 'dot')]),
                 table('The derivatives along each coordinate: the mass over the revolution, kg s per m, and the smooth '
                       'maximum, per m', ['coordinate', 'mass', 'expansion', 'reverse sweep', 'relative difference'],
                       [[s_['coordinate'], f'{s_["mass"]:.10e}', f'{s_["expansion"]:.12e}', f'{s_["reverse"]:.12e}',
                         f'{rv:.2e}'] for s_, rv in zip(sens, rel)]))
    write('fig_derivatives', fig)

# ---------------------------------------------------------------- the root section, by the program's law over the rectangle
SECTION = os.path.join(os.path.dirname(os.path.abspath(sys.argv[1])), 'section.json')
if os.path.exists(SECTION):
    SC = json.load(open(SECTION))
    ys, zs = np.array(SC['ys']), np.array(SC['zs'])
    TEXT = {'initial': 'uniform blade', 'power': 'optimum, r<tspan baseline-shift="sub" font-size="8">P</tspan> = 0.05 kg/W',
            'physical': 'optimum, r<tspan baseline-shift="sub" font-size="8">P</tspan> = 0.005 kg/W'}
    WHERE = {(0.5, 0.5): 'corner y = +c/2, z = +h/2', (-0.5, 0.5): 'corner y = −c/2, z = +h/2',
             (0.5, -0.5): 'corner y = +c/2, z = −h/2', (-0.5, -0.5): 'corner y = −c/2, z = −h/2',
             (0.0, 0.5): 'middle of the face z = +h/2', (0.0, -0.5): 'middle of the face z = −h/2'}
    KPX, PW = 3200.0, 760                     # px per metre, the same for the three sections
    cx, y0, body = PW / 2, 6.0, []
    r_node = ROOT + SC['physical']['node']['x']
    for n in NAMES:
        d = SC[n]
        cw, hh = d['c'] * KPX, d['h'] * KPX
        left, top = cx - cw / 2, y0 + 20
        grid = np.array(d['node']['grid'])
        body.append(f'<text class="alabel" x="{left:.1f}" y="{y0 + 13:.1f}">{TEXT[n]}: chord {100 * d["c"]:.2f} cm, '
                    f'thickness {100 * d["h"]:.2f} cm, largest {d["node"]["largest"]:.3f}</text>')
        rh, cwid = hh / len(zs), cw / len(ys)
        for k in range(len(zs)):                       # rows from the face z = +h/2 at the top to z = -h/2
            row = grid[len(zs) - 1 - k]
            bins = [bin_of(v) for v in row]
            j = 0
            while j < len(ys):
                m = j
                while m + 1 < len(ys) and bins[m + 1] == bins[j]:
                    m += 1
                body.append(f'<rect class="{bins[j]}" x="{left + j * cwid:.2f}" y="{top + k * rh:.2f}" '
                            f'width="{(m - j + 1) * cwid + 0.3:.2f}" height="{rh + 0.3:.2f}"/>')
                j = m + 1
        body.append(f'<rect class="outline {CLS[n]}" style="stroke-width:1.2" x="{left - 1.1:.2f}" y="{top - 1.1:.2f}" '
                    f'width="{cw + 2.2:.2f}" height="{hh + 2.2:.2f}"/>')
        for (a, t), v in zip(SC['points'], d['node']['six']):
            tip = f'{v:.4f}|failure index, {WHERE[(a, t)]}, first node r = {r_node:.4f} m; root face {d["face"]["six"][SC["points"].index([a, t])]:.4f}'
            body.append(f'<circle class="dot" style="fill:var(--ink)" cx="{cx + a * cw:.2f}" cy="{top + (0.5 - t) * hh:.2f}" '
                        f'r="3.6" tabindex="0" data-tip="{esc(tip)}"/>')
        if n == 'initial':
            body.append(f'<text class="btext" x="{left - 8:.1f}" y="{top + 6:.1f}" text-anchor="end">upper face, z = +h/2</text>')
            body.append(f'<text class="btext" x="{left - 8:.1f}" y="{top + hh + 2:.1f}" text-anchor="end">lower face, z = −h/2</text>')
            body.append(f'<text class="btext" x="{left:.1f}" y="{top + hh + 15:.1f}" text-anchor="middle">y = −c/2</text>')
            body.append(f'<text class="btext" x="{left + cw:.1f}" y="{top + hh + 15:.1f}" text-anchor="middle">y = +c/2</text>')
        y0 = top + hh + (24 if n == 'initial' else 14)
    bar = 0.05 * KPX
    body.append(f'<line class="axis" x1="{cx - bar / 2:.1f}" x2="{cx + bar / 2:.1f}" y1="{y0 + 8:.1f}" y2="{y0 + 8:.1f}"/>'
                f'<line class="axis" x1="{cx - bar / 2:.1f}" x2="{cx - bar / 2:.1f}" y1="{y0 + 4:.1f}" y2="{y0 + 12:.1f}"/>'
                f'<line class="axis" x1="{cx + bar / 2:.1f}" x2="{cx + bar / 2:.1f}" y1="{y0 + 4:.1f}" y2="{y0 + 12:.1f}"/>'
                f'<text class="tick" x="{cx:.1f}" y="{y0 + 24:.1f}" text-anchor="middle">5 cm</text>')
    PH = int(y0 + 30)
    sections = (f'<div class="planform"><div class="scroll"><svg class="chart wide" viewBox="0 0 {PW} {PH}" role="img" '
                f'aria-label="The section of each blade at its first node to one scale, coloured by the failure index">'
                + ''.join(body) + '</svg></div></div>')
    pz = Panel('Through the thickness, at the edge y = +c/2', 'height z in the section, cm', 'failure index', (-1.0, 1.0),
               (0.0, 1.2), xt=[-1, -0.5, 0, 0.5, 1], digits=4, xunit=' cm', xname='z')
    pz.bound(1.0, 'the bound')
    py = Panel('Across the chord, on the face z = −h/2', 'position y across the chord, cm', 'failure index', (-10.0, 10.0),
               (0.0, 1.2), xt=[-10, -5, 0, 5, 10], digits=4, xunit=' cm', xname='y')
    py.bound(1.0, 'the bound', left=True)
    for n in NAMES:
        d = SC[n]
        grid = np.array(d['node']['grid'])
        pz.line((100 * d['h'] * zs).tolist(), grid[:, -1].tolist(), CLS[n], PLAIN[n])
        py.line((100 * d['c'] * ys).tolist(), grid[0, :].tolist(), CLS[n], PLAIN[n])
    rows = []
    for n in NAMES:
        d = SC[n]
        rows.append([LABEL[n], f'{100 * d["c"]:.2f}', f'{100 * d["h"]:.2f}']
                    + [f'{v:.4f}' for v in d['node']['six']] + [f'{d["face"]["largest"]:.4f}'])
    def layer(w):                      # the layer above the bound: its depth at the edge +c/2, its length on the lower face
        d = SC['physical']; g_ = np.array(d[w]['grid'])
        zc, yc = np.interp(1.0, g_[::-1, -1], zs[::-1]), np.interp(1.0, g_[0, :], ys)
        return (zc + 0.5) * d['h'] * 1e3, (0.5 - yc) * d['c'] * 100
    dn, ln = layer('node')
    fig = (f'<figure class="fig" id="fig-section"><figcaption><b>Figure 2c.</b> The section of each blade at its first node, '
           f'r = {r_node:.3f} m, to one scale and viewed from the tip toward the root, with y across the chord to the right '
           f'and z up. The colour is the failure index by the program\'s own law, the Green strain of the beam\'s placement, '
           f'evaluated over the whole rectangle; the dots are the six points at which the program samples it. Below, the '
           f'index through the thickness at the edge y = +c/2 and across the chord on the face z = −h/2. At this scale '
           f'the layer above the bound in the physical optimum is a hairline on the lower face, at most {dn:.2f} mm deep, '
           f'at the edge y = +c/2, and {ln:.1f} cm along its {100 * SC["physical"]["c"]:.1f} cm chord; the profiles '
           f'show it.</figcaption>'
           f'<div class="legend scale">{scale}</div>' + sections
           + f'<div class="panels two">{pz.svg("Failure index through the thickness at the edge y = +c/2")}'
           + f'{py.svg("Failure index across the chord on the face z = -h/2")}</div>'
           + legend([(CLS[n], LABEL[n], 'line') for n in NAMES])
           + table('The failure index at the six points of the section, first node, and its largest at the root face',
                   ['blade', 'chord, cm', 'thickness, cm'] + [WHERE[tuple(p)] for p in SC['points']]
                   + ['largest at the root face'], rows) + '</figure>')
    write('fig_section', fig)
print('figures written to', OUT)

# ---------------------------------------------------------------- the weight of the smooth maximum
WEIGHT = os.path.join(os.path.dirname(os.path.abspath(sys.argv[1])), 'weight.json')
WRUNS = os.path.join(os.path.dirname(os.path.abspath(sys.argv[1])), 'weight_runs.json')
if os.path.exists(WEIGHT) and os.path.exists(WRUNS):
    WG = json.load(open(WEIGHT))
    WR = sorted(json.load(open(WRUNS)), key=lambda q: q['rho'])
    w_least = 0.3478548451374538 / (2 * 32) / 6          # one section point at an outer Gauss node, of the mean
    c_w = math.log(1.0 / w_least)
    rhos = WG['rhos']
    pa = Panel('The gap on the stored blades', 'weight ρ', 'largest nodal index less ks', (1.0, 1.0e5), (1.0e-9, 1.0),
               logy=True, logx=True, xt=[1, 10, 100, 1000, 1.0e4, 1.0e5], digits=4, xname='ρ')
    for n in NAMES:
        pa.line(rhos, [q['gap_ks'] for q in WG[n]['rows']], CLS[n], PLAIN[n])
    pa.line(rhos, [c_w / v for v in rhos], 'ref', 'ln(1/w)/ρ')
    pa.line(rhos, [q['gap_induced'] for q in WG['physical']['rows']], 's2', 'induced mean, optimum rP 0.005',
            width=1.3, opacity=0.4)
    rr = [q['rho'] for q in WR]
    dense = [10 ** (math.log10(70) + k * (math.log10(4500) - math.log10(70)) / 60) for k in range(61)]
    lo = min(min(q['peak'] for q in WR), 1.0) - 0.01
    hi = max(q['face'] for q in WR) + 0.01
    pb = Panel('The blade optimized at each weight', 'weight ρ', 'failure index', (70, 4500), (lo, hi), logx=True,
               xt=[100, 300, 1000, 3000], digits=5, xname='ρ')
    pb.bound(1.0, 'bound', left=True)
    pb.body.append('<polyline class="ln ref" points="' + ' '.join(f'{pb.X(v):.2f},{pb.Y(1.0 + c_w / v):.2f}' for v in dense) + '"/>')
    pb.record('1 + ln(1/w)/ρ', 'ref', rr, [1.0 + c_w / v for v in rr])
    pb.line(rr, [q['peak'] for q in WR], 's2', 'largest nodal index', dots=True)
    pb.line(rr, [q['face'] for q in WR], 's2', 'root face', width=1.3, opacity=0.45)
    for q in WR:
        pb.front.append(f'<circle class="face s2" cx="{pb.X(q["rho"]):.2f}" cy="{pb.Y(q["face"]):.2f}" r="4.5" tabindex="0" '
                        f'data-tip="{q["face"]:.4f}|root face at ρ = {q["rho"]:g}, stress {q["face_pct"]:+.2f} per cent"/>')
    J0 = WR[0]['J']
    ks100 = next(q['ks'] for q in WG['physical']['rows'] if q['rho'] == WR[0]['rho'])
    pred = {q['rho']: WR[0]['mu_ks'] * (q['ks'] - ks100) for q in WG['physical']['rows']}
    dJ = [1e6 * (q['J'] - J0) / J0 for q in WR]
    dP = [1e6 * pred[v] / J0 for v in rr]
    top = max(dJ + dP) * 1.15 + 1.0
    pc = Panel('What the sharper weight costs', 'weight ρ', 'J less J at ρ = 100, per million', (70, 4500), (0.0, top),
               logx=True, xt=[100, 300, 1000, 3000], digits=4, xname='ρ')
    pc.line(rr, dJ, 's2', 'optimized again', dots=True)
    pc.line(rr, dP, 'ref', 'μ times the rise of ks on the stored blade')
    its_top = max(q['iterates'] for q in WR) * 1.15
    pd = Panel('Iterates of the design', 'weight ρ', 'iterates to the tolerance', (70, 4500), (0.0, its_top), logx=True,
               xt=[100, 300, 1000, 3000], digits=4, xname='ρ')
    pd.line(rr, [q['iterates'] for q in WR], 's2', 'iterates', dots=True)
    fig = figure('fig-weight',
                 '<b>Figure 9.</b> The weight ρ of the smooth maximum ks. Top left, on the three stored blades, the largest '
                 'nodal index less ks, with ln(1/w)/ρ, w the share of one section point at an outer node in the mean, and '
                 'the induced mean of the stress-limited blade. Top right, the stress-limited blade optimized again at each '
                 'weight: its largest nodal index, its root face and the a priori bound. Below, the rise of the objective, '
                 'beside the multiplier times the rise of ks on the stored blade, and the iterates of each optimization.',
                 [pa.svg('Gap of the smooth maximum against its weight on three blades'),
                  pb.svg('Largest nodal index and root face of the blade optimized at each weight'),
                  pc.svg('Rise of the objective against the weight'), pd.svg('Iterates against the weight')],
                 legend([(CLS[n], LABEL[n], 'line') for n in NAMES] + [('ref', 'a priori, from w alone', 'line'),
                        ('s2', 'induced mean', 'faint'), ('', 'root face', 'face')]),
                 table('The stress-limited blade optimized at each weight',
                       ['ρ', 'ended', 'iterates', 'J, kg s', 'μ<sub>ks</sub>', 'largest nodal index', 'root face',
                        'gap × ρ', 'h<sub>1</sub>, mm', 'c<sub>1</sub>, mm'],
                       [[f'{q["rho"]:g}', q['ended'], q['iterates'], f'{q["J"]:.10f}', f'{q["mu_ks"]:.4e}', f'{q["peak"]:.5f}',
                         f'{q["face"]:.5f}', f'{q["gap_rho"]:.3f}', f'{q["h"][0] * 1e3:.3f}', f'{q["c"][0] * 1e3:.2f}']
                        for q in WR]))
    write('fig_weight', fig)

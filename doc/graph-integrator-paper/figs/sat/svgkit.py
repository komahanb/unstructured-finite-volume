"""The SVG helpers of the gallery pages, copied from rotor/rotor_svg.py so that the rotor's script stays as it is: a
panel (a plot box with hairline grid, ticks, axis labels, series as lines, steps or bars, and the JSON of its hover
readout), a legend, a table view and a figure. Colours and type are the page's tokens."""
import html, json, math, os, sys
import numpy as np

W, H = 380, 236
ML, MR, MT, MB = 52, 14, 12, 40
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
                 yunit='', xname='x', w=W, h=H):
        self.title, self.xlabel, self.ylabel, self.xdom, self.ydom, self.logy = title, xlabel, ylabel, xdom, ydom, logy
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

    def line(self, x, y, cls, label, width=None, opacity=None, hover=True, dots=False, only_dots=False):
        pts = ' '.join(f'{self.X(a):.2f},{self.Y(b):.2f}' for a, b in zip(x, y))
        style = ''
        if width:
            style += f'stroke-width:{width};'
        if opacity:
            style += f'stroke-opacity:{opacity};'
        if not only_dots:
            self.body.append(f'<polyline class="ln {cls}" points="{pts}"' + (f' style="{style}"' if style else '') + '/>')
        if dots or only_dots:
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

    def steps(self, values, cls, label, edges, width=None, opacity=None, hover=True):
        EDGES = edges
        CENTRES = [(a + b) / 2 for a, b in zip(edges[:-1], edges[1:])]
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

    def bound(self, y, text):
        self.body.append(f'<line class="bound" x1="{self.x0}" x2="{self.x1}" y1="{self.Y(y):.2f}" y2="{self.Y(y):.2f}"/>')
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
                g.append(f'<text class="tick" x="{px:.2f}" y="{self.yb + 15}" text-anchor="middle">{esc(tick_text(x))}</text>')
        g.append(f'<line class="axis" x1="{self.x0}" x2="{self.x1}" y1="{self.yb}" y2="{self.yb}"/>')
        g.append(f'<text class="alabel" x="{(self.x0 + self.x1) / 2:.1f}" y="{self.h - 6}" text-anchor="middle">{self.xlabel}</text>')
        g.append(f'<text class="alabel" transform="translate(13,{(self.yb + self.yt_px) / 2:.1f}) rotate(-90)" '
                 f'text-anchor="middle">{self.ylabel}</text>')
        clip = (f'<clipPath id="{self.clip}"><rect x="{self.x0}" y="{self.yt_px - 4}" width="{self.x1 - self.x0}" '
                f'height="{self.yb - self.yt_px + 8}"/></clipPath>')
        data = dict(x0=self.x0, x1=self.x1, xd=self.xdom, digits=self.digits, xunit=self.xunit, yunit=self.yunit,
                    xname=self.xname, series=self.series)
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
        elif kind == 'dash':
            key = '<svg class="lk" viewBox="0 0 22 10" aria-hidden="true"><line class="ln ref" x1="1" x2="21" y1="5" y2="5"/></svg>'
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


def write(out, name, text):
    import os as _os
    open(_os.path.join(out, name + '.html'), 'w').write(text)

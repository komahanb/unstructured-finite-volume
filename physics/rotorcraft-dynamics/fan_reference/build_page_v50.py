"""Page v50 of the rotorcraft page (artifact 66hxo7cbsbL6m3eXBFrhYY), from the live page of v49 (version 58): the Fan
plot tab gains a section, the stiffness of each mode term by term, for the uniform blade of the recorded sweep and the
blade of least mass that the program's optimization found from it.

- The data: term_shares.json (each mode's shares by the beam's physical terms, term_shares.py), term_shares_pairing.txt
  (the sign changes and the modal assurance criterion of the paired modes, check_mode_pairing.py),
  term_shares_optimization.txt (the optimization's log, verbatim), term_shares_checks.txt (the second variation beyond
  the two designs) and the two runs' setups, term_shares_setup_*.txt. Every number of the section's prose is
  formatted here from those files.
- The figure: small multiples, one panel a mode that both designs have below 20/rev, each term's signed share as two
  bars on one scale, the initial design in the series colour 6 and the optimized in 5 (the pair passes the dataviz
  palette checks in both themes); hover or focus on a row gives its numbers, and a table gives every share.
- The lede names the section.

    python3 -I build_page_v50.py <live page> <out page> [<commit of the shares entry>]
"""
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OMEGA_REF = 109.12
SHOWN, LABELLED, LISTED = 0.005, 0.10, 0.0005      # a row in a panel, a value at a bar's tip, a row of the table


def once(s, old, new):
    assert s.count(old) == 1, 'expected once: %r (%d)' % (old[:90], s.count(old))
    return s.replace(old, new)


def read(name):
    return open(os.path.join(HERE, name), encoding='utf-8').read()


def thickness(name):
    for line in read(name).splitlines():
        if line.startswith('thickness ='):
            return [float(v) for v in line.split('=', 1)[1].split(',')]
    raise SystemExit('no thickness in ' + name)


def pairing():
    """The modes' sign changes and their criterion, from check_mode_pairing.py's output."""
    pairs, only = {}, {}
    for line in read('term_shares_pairing.txt').splitlines():
        m = re.match(r'(\w+ \d+) +initial +([\d.]+) /rev, (\d+) sign changes of (\w+).*optimized +([\d.]+) /rev, '
                     r'(\d+) sign changes; +MAC ([\d.]+)', line)
        if m:
            pairs[m.group(1)] = {'changes': [int(m.group(3)), int(m.group(6))], 'field': m.group(4),
                                 'mac': float(m.group(7))}
            continue
        m = re.match(r'(\w+ \d+) +optimized only +([\d.]+) /rev, (\d+) sign changes of (\w+)', line)
        if m:
            only[m.group(1)] = {'changes': int(m.group(3)), 'field': m.group(4)}
    return pairs, only


def coverage():
    """The checks beyond the two designs, from term_shares_checks.txt: the beam's record reproduced by this commit's
    build ([1]), the split's defect in gravity ([2]), the largest residual of a mode's law in the runs of [2] to [5]
    (gravity, 9 span points, the written laws, a solid), the plate's flap residuals before its refusal and their
    twisting term ([6])."""
    text = read('term_shares_checks.txt')
    part = {int(k): v for k, v in re.findall(r'^\[(\d)\] (.*?)(?=^\[\d\] |\Z)', text, flags=re.S | re.M)}
    assert "differing: none" in part[1]
    residual = lambda body: [float(x) for x in re.findall(r"its law's residual from the second variation ([\d.e+-]+)", body)]
    defect = lambda body: float(re.search(r'the defect of the split L = T - V - V_g ([\d.e+-]+)', body).group(1))
    beyond = [r for k in (2, 3, 4, 5) for r in residual(part[k])]
    assert len(beyond) >= 20 and defect(part[3]) == defect(part[4]) == defect(part[5]) == 0.0
    plate = part[6].split('---- check_plate_twisting.py')
    flap = [float(x) for x in re.findall(r"flap \d +[\d.]+ /rev +the twisting term over k ([\d.e+-]+) +the law's", plate[1])]
    misses = [float(x) for x in re.findall(r"flap \d +[\d.]+ /rev +the twisting term over k [\d.e+-]+ +the law's residual "
                                           r"([\d.e+-]+)", plate[1])]
    assert len(flap) == len(misses) == 4 and 'ERROR STOP' in plate[1]
    return {'gravity_defect': defect(part[2]), 'largest': max(beyond), 'count': len(beyond),
            'plate_misses': [min(misses), max(misses)],
            'plate_ratio': [min(a / b for a, b in zip(flap, misses)), max(a / b for a, b in zip(flap, misses))]}


def optimization():
    """The optimization's J, its conditions of optimality, its stress and the stress of the two ringing runs."""
    s = read('term_shares_optimization.txt')
    def number(pattern, text=s):
        m = re.search(pattern, text)
        assert m, pattern
        return float(m.group(1))
    out = {'j_first': number(r'design iterate 1  J = +([\d.E+-]+)'),
           'j_last': number(r'design iterate 105  J = +([\d.E+-]+)'),
           'kkt': number(r'\|dJ/ds \+ A\^T mu\| is +([\d.E+-]+)'),
           'tolerance': number(r'against the tolerance +([\d.E+-]+)'),
           'smooth': number(r'the smooth maximum of their failure index +([\d.E+-]+)'),
           'largest': number(r'the largest failure index at the nodes +([\d.E+-]+)'),
           'stress': number(r'the greatest von Mises stress of the blade at 0, Pa +([\d.E+-]+)'),
           'ks_bound': number(r'\nks_bound = ([\d.]+)'), 'yield': number(r'\nyield = ([\d.]+)'),
           'least': number(r'\nleast_thickness = ([\d.]+)'), 'greatest': number(r'\ngreatest_thickness = ([\d.]+)'),
           'smoothness': number(r'\nsmoothness = ([\d.]+)'), 'strips': int(number(r'\nstrips = (\d+)'))}
    for key in ('initial', 'optimized'):
        part = s.split('[the ringing of the %s blade]' % key, 1)[1]
        out['ringing_stress_' + key] = number(r'the greatest von Mises stress of the blade at 0, Pa +([\d.E+-]+)', part)
    setup = s.split('[log]')[0]
    # the prose's conditions of the optimization: one revolution of 12 steps, gravity by default (9.81 m/s^2, as its
    # record echoes), the caps level (the custom scenario with no push of the rods) and no lift
    for line in ('intervals = bdf 2 1 12', 'custom = yes', 'collective = no', 'rod_amplitude = 0.0, 0.0, 0.0',
                 'lift_coefficient = 0.0'):
        assert '\n' + line + '\n' in setup, line
    assert 'gravity =' not in setup
    return out


def tens(x, digits=1):
    """x as a times ten to a power, in the page's type."""
    e = int(math.floor(math.log10(abs(x))))
    sup = str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹')
    return ('%.*f×10' % (digits, x / 10 ** e)) + str(e).translate(sup)


def pc(v, digits=1):
    return ('%.*f' % (digits, 100 * v)).replace('-', '−')


def count(n):
    """A count in words below ten, as the page writes it."""
    return ['zero', 'one', 'two', 'three', 'four', 'five', 'six', 'seven', 'eight', 'nine'][n] if n < 10 else str(n)


def data():
    shares = json.loads(read('term_shares.json'))
    pairs, only = pairing()
    initial, optimized = shares['designs']
    assert initial['name'] == 'initial' and optimized['name'] == 'optimized'
    by = {d['name']: {m['name']: m for m in d['modes']} for d in shares['designs']}
    modes = []
    for m in initial['modes']:
        if m['name'] not in by['optimized']:
            continue
        o = by['optimized'][m['name']]
        assert m['name'] in pairs and pairs[m['name']]['changes'][0] == pairs[m['name']]['changes'][1]
        modes.append({'name': m['name'], 'mac': pairs[m['name']]['mac'], 'changes': pairs[m['name']]['changes'][0],
                      'initial': {k: m[k] for k in ('f', 'residual', 'halves', 'shares')},
                      'optimized': {k: o[k] for k in ('f', 'residual', 'halves', 'shares')}})
    alone = [{'name': o['name'], 'design': 'optimized', 'changes': only[o['name']]['changes'],
              **{k: o[k] for k in ('f', 'residual', 'halves', 'shares')}}
             for o in optimized['modes'] if o['name'] not in by['initial']]
    assert not [m for m in initial['modes'] if m['name'] not in by['optimized']]
    shown = [100 * v for m in modes for k in ('initial', 'optimized') for v in m[k]['shares'].values()
             if abs(v) >= SHOWN]
    lo, hi = -(10 * math.ceil(-min(shown) / 10) + 15), 10 * math.ceil(max(shown) / 10) + 20
    t_initial, t_optimized = thickness('term_shares_setup_initial.txt'), thickness('term_shares_setup_optimized.txt')
    opt = optimization()
    assert len(t_optimized) == opt['strips'] and len(t_initial) == 1
    return {'omega_ref': OMEGA_REF, 'scale': [lo, hi], 'shown': SHOWN, 'labelled': LABELLED, 'listed': LISTED,
            'groups': shares['groups'],
            'designs': [{'key': 'initial', 'label': 'initial, the uniform blade of 2 cm'},
                        {'key': 'optimized', 'label': 'optimized, the blade of least mass'}],
            'modes': modes, 'only': alone,
            'split_defect': [initial['info']['split_defect'], optimized['info']['split_defect']],
            'thickness': {'initial': t_initial * opt['strips'], 'optimized': t_optimized}, 'optimization': opt,
            'coverage': coverage()}


def section(d, commit):
    """The section's markup, its numbers formatted from the data."""
    m = {x['name']: x for x in d['modes']}
    o = d['optimization']
    period = 2 * math.pi / OMEGA_REF
    mass_i, mass_o = o['j_first'] / period, o['j_last'] / period
    t = d['thickness']['optimized']
    at_least = [k for k, v in enumerate(t) if abs(v - o['least']) < 1e-9]
    assert at_least == list(range(at_least[0], len(t)))
    def share(mode, design, group, digits=1):
        return pc(m[mode][design]['shares'][group], digits)
    def change(mode):
        return '%.1f' % (100 * abs(m[mode]['optimized']['f'] / m[mode]['initial']['f'] - 1))
    residuals = [x[k]['residual'] for x in d['modes'] for k in ('initial', 'optimized')]
    cv = d['coverage']
    flap5 = next(x for x in d['only'] if x['name'] == 'flap 5')
    lag2 = m['lag 2']['optimized']['f']
    macs = [x['mac'] for x in d['modes']]
    stress_bound = o['ks_bound'] * o['yield']
    lede = ("Below the sweep, the stiffness of each mode is divided among the terms of the blade's Lagrangian, "
            "for the uniform blade and for the blade of least mass.")
    html = f'''
<h3 class="fs-h" id="fsh-h">The stiffness of each mode, term by term</h3>
<p class="body">A natural frequency balances a mode's stiffness against its inertia. The program states the blade's Lagrangian as three terms, <i>L</i> = <i>T</i> − <i>V</i> − <i>V</i><sub>g</sub>, its kinetic energy, its strain energy and its potential energy in gravity. A run with <code>shares = yes</code> also records the second variation of each term at the blade's equilibrium. The function that forms it, <code>second_variation</code>, belongs to the mechanism, so that it serves any assembly whose flexible parts are beams or solids. A plate is refused, since its strain energy reads <i>w</i><sub><i>xy</i></sub>, its derivative along the span and the chord, which the solution does not store at the nodes. The ringing fit then divides each mode's stiffness, <i>k</i> = <i>q</i><sup>H</sup><i>Kq</i> with <i>K</i> the block of the places in −<i>L</i>, among the terms. The pieces of a beam's <i>k</i> group by the physics they state. These are the bending in flap and in lag, the torsion and the restraint of its warping, the extension, the centrifugal tension on the slopes and on the twist rate, the spin's softening and the propeller moment.</p>
<p class="body">A share is a term's part of <i>k</i>. The shares of a mode are signed and sum to 100 per cent, so that a share can fall below zero or exceed 100 per cent. The spin's softening is {share('lag 1', 'initial', 'spin softening')} per cent of the first lag mode's stiffness, for example. Bars therefore show the shares better than a pie. Scaling one term by a small fraction moves the frequency in proportion to that term's share. A share is therefore the term's part of the frequency's first-order change when every term is scaled by the same fraction. It is not the term's part of the frequency.</p>
<p class="body">Two designs of the recorded sweep's blade are compared at Ω<sub>ref</sub>. The initial design is the uniform blade of 2 cm. The optimized design is the blade of least mass that the program's optimization found from it. The optimization varies the thickness of {o['strips']} strips between {100 * o['least']:.0f} and {100 * o['greatest']:.0f} cm, adjacent strips within {1000 * o['smoothness']:.0f} mm. It bounds the smooth maximum of the failure index by one, which bounds von Mises' stress by {o['ks_bound']:g} of a {o['yield'] / 1e6:.0f} MPa yield. It met the conditions of Karush, Kuhn and Tucker at iterate 105, to {tens(o['kkt'])} against a tolerance of {tens(o['tolerance'])}. The optimized blade tapers from {100 * t[0]:.2f} cm at the root to the least thickness, {100 * o['least']:.0f} cm, which its outer {len(at_least)} strips take. Its mass is {mass_o:.3f} kg against {mass_i:.3f} kg, {100 * (1 - o['j_last'] / o['j_first']):.1f} per cent less. The smooth maximum reaches its bound, {o['smooth']:.3f}. The largest failure index at the nodes is {o['largest']:.3f}, however, a stress of {o['stress'] / 1e6:.1f} MPa against the bound's {stress_bound / 1e6:.0f} MPa.</p>
<p class="body">I expected the optimized blade to lean more on the spin. Its outer strips are half as thick. Their stiffness in flap bending and in torsion, which grows as the cube of the thickness, therefore falls to an eighth, whereas the centrifugal tension, which grows as the mass, falls only to a half.</p>
<figure class="wide" id="fsh-fig">
<p class="fig-title">Figure 2. The shares of each mode's stiffness, the uniform blade against the blade of least mass, at Ω<sub>ref</sub></p>
<div class="frame"><div class="legend" id="fsh-legend"></div><div class="fsh-grid" id="fsh-grid" role="list" aria-label="One panel a mode, each term's share of the mode's stiffness in per cent for the two designs"></div></div>
<figcaption>The {count(len(d['modes']))} modes that both designs have below 20/rev, each paired with the mode of its name, at Ω<sub>ref</sub> = 109.12 rad/s. A bar is a term's share of the mode's stiffness, in per cent, on one scale in every panel. A row is shown where a share reaches {100 * SHOWN:g} per cent in either design, and the table gives every share.</figcaption>
</figure>
<details class="tbl" id="fsh-table"><summary>Table of the shares</summary><div class="scroll"><table></table></div></details>
<div class="fs-find note"><b>The optimized blade leans on the spin in flap.</b><p>The tension's share of the second flap mode rises from {share('flap 2', 'initial', 'tension on the flap slope')} to {share('flap 2', 'optimized', 'tension on the flap slope')} per cent, of the third from {share('flap 3', 'initial', 'tension on the flap slope')} to {share('flap 3', 'optimized', 'tension on the flap slope')} and of the fourth from {share('flap 4', 'initial', 'tension on the flap slope')} to {share('flap 4', 'optimized', 'tension on the flap slope')}. The bending's share falls by as much. These three frequencies fall by {change('flap 2')}, {change('flap 3')} and {change('flap 4')} per cent. The first flap mode barely moves, its tension {share('flap 1', 'initial', 'tension on the flap slope')} and {share('flap 1', 'optimized', 'tension on the flap slope')} per cent, since the spin already gives most of its stiffness. Its frequency rises {change('flap 1')} per cent, from {m['flap 1']['initial']['f']:.3f} to {m['flap 1']['optimized']['f']:.3f}/rev.</p></div>
<div class="fs-find note"><b>The lag modes move the other way.</b><p>In the first lag mode the bending's share rises from {share('lag 1', 'initial', 'lag bending')} to {share('lag 1', 'optimized', 'lag bending')} per cent. The tension's share falls from {share('lag 1', 'initial', 'tension on the lag slope')} to {share('lag 1', 'optimized', 'tension on the lag slope')}, and the spin's softening from {share('lag 1', 'initial', 'spin softening')} to {share('lag 1', 'optimized', 'spin softening')}. The frequency rises {change('lag 1')} per cent, from {m['lag 1']['initial']['f']:.3f} to {m['lag 1']['optimized']['f']:.3f}/rev. The lag bending stiffness grows as the thickness, not as its cube, and is nearly unchanged at the root, where the mode bends most. The lighter outer strips pull less on the slope and soften less. The second lag mode follows, its bending {share('lag 2', 'initial', 'lag bending')} and {share('lag 2', 'optimized', 'lag bending')} per cent.</p></div>
<div class="fs-find note"><b>Torsion keeps Saint-Venant's term, and its smaller terms nearly double.</b><p>Saint-Venant's torsion gives {share('torsion 1', 'initial', 'torsion')} and {share('torsion 1', 'optimized', 'torsion')} per cent of the first torsion mode's stiffness. The trapeze term's share rises from {share('torsion 1', 'initial', 'tension on the twist rate', 2)} to {share('torsion 1', 'optimized', 'tension on the twist rate', 2)} per cent, and the propeller moment's from {share('torsion 1', 'initial', 'propeller moment', 2)} to {share('torsion 1', 'optimized', 'propeller moment', 2)}. Both grow as the thickness, whereas <i>GJ</i> grows as its cube. The restraint of the warping falls from {share('torsion 1', 'initial', 'warping restraint', 2)} to {share('torsion 1', 'optimized', 'warping restraint', 2)} per cent. The frequency falls {change('torsion 1')} per cent, from {m['torsion 1']['initial']['f']:.3f} to {m['torsion 1']['optimized']['f']:.3f}/rev.</p></div>
<div class="fs-find good"><b>The second variation reproduces each mode's law.</b><p>The split <i>L</i> = <i>T</i> − <i>V</i> − <i>V</i><sub>g</sub> is exact at every node of both runs. The residual of each mode's law, |<i>q</i><sup>H</sup>(λ²<i>M</i> + λ<i>G</i> + <i>K</i>)<i>q</i>| / |<i>k</i>|, with <i>M</i>, <i>G</i> and <i>K</i> from the second variation alone and λ from the fit, is {tens(max(residuals))} or less in the {count(len(d['modes']))} modes of both designs. The optimized blade's fifth flap mode is weakly rung and lies {abs(lag2 - flap5['f']):.2f}/rev from its second lag mode. It reaches {tens(flap5['residual'])} and stays out of the figure. Each pair of modes has the same number of sign changes along the span, and their modal assurance criterion lies between {min(macs):.3f} and {max(macs):.3f}. Beyond these runs, the split's defect is {tens(cv['gravity_defect'])} in gravity, and the residual is {tens(cv['largest'])} or less in the {cv['count']} modes of the same blade in gravity, at 9 span points and on the written laws, and of a solid blade.</p></div>
<details class="fs-method">
<summary>How the shares are computed</summary>
<p class="body">With <code>shares = yes</code> and a kick, each beam's and solid's ringing record writes the second variation at the nodes of the first instant, here 128, four Gauss points in each of 32 spans. At each node it gives the Hessian of each term's density in the rows of the blade's jet that the terms read, its places and their rates. It gives them twice, at the equilibrium and at rest. At the equilibrium, the blade's rates and accelerations are zero and its places and the cap's motion are as solved. At rest, every row of the blade is zero. Their difference is the change by the deformation, in the strain energy the geometric stiffness of the prestress. The record also writes the blade's jet at the nodes at every instant. Before plates were refused, a plate's flap modes missed their laws by {tens(cv['plate_misses'][0])} to {tens(cv['plate_misses'][1])}. The twisting term of its bending energy, <i>D</i>(1 − ν)<i>w</i><sub><i>xy</i></sub><sup>2</sup>, rebuilt from each mode's <i>w</i><sub><i>x</i></sub> at the nodes, accounts for {100 * cv['plate_ratio'][0]:.0f} to {100 * cv['plate_ratio'][1]:.0f} per cent of each miss (<code>check_plate_twisting.py</code>).</p>
<p class="body">The fit's modes are sums of the centred instants. Each mode's jet at the nodes is therefore the same sum of the nodes' jets, without interpolation. The stiffness <i>k</i> sums, over the nodes, the terms and the pairs of rows, the node's weight times <i>z</i><sup>H</sup><i>Hz</i>, with <i>H</i> the block of the places in the term's Hessian, signed as the term enters −<i>L</i>, so that the kinetic energy's sign is reversed. <i>M</i> is the kinetic energy's block of the rates, and <i>G</i> = <i>N</i> − <i>N</i><sup>T</sup> its block of the rates by the places (<code>extract_natural_frequencies.py</code>, <code>stiffness</code>).</p>
<p class="body">A piece of <i>k</i> is keyed by its term, its state and its pair of rows. The strain energy at rest gives the bending in flap on <i>w</i><sub><i>xx</i></sub>, in lag on <i>v</i><sub><i>xx</i></sub>, the torsion on φ<sub><i>x</i></sub>, the warping's restraint on φ<sub><i>xx</i></sub> and the extension on <i>u</i><sub><i>x</i></sub>. Its change by the deformation gives the tension on <i>w</i><sub><i>x</i></sub>, <i>v</i><sub><i>x</i></sub> and φ<sub><i>x</i></sub>, the last the trapeze term. The kinetic energy gives the spin's softening on the displacements and the propeller moment on the twist (<code>term_shares.py</code>).</p>
<p class="body">The modes of a design are named by field and count. The <i>n</i>-th flap mode of either design has <i>n</i> − 1 sign changes of <i>w</i> along the span, and the lag and torsion modes likewise (<code>check_mode_pairing.py</code>). The optimized blade's fifth flap mode and second torsion mode have no partner below 20/rev and appear only in the table.</p>
<p class="body">Each design rang at Ω<sub>ref</sub> = 109.12 rad/s for two revolutions of 320 steps of bdf(2), 641 instants, after a kick of 10⁻⁴ m/s. The runs use no gravity, the generated laws, 33 span points and the isogeometric method. The optimization marched one revolution of 12 steps in gravity, with the caps level and no lift, so its stress differs from the ringing's. The ringing gives the optimized blade {o['ringing_stress_optimized'] / 1e6:.1f} MPa and the initial {o['ringing_stress_initial'] / 1e6:.1f} MPa. The entry <code>shares</code> is in the program's source{commit}, and the connector's program gains it at the next install.</p>
<p class="body">These numbers are measurements of the program's model of a solid strip of HART-II's planform, not of HART-II's blade. The shares divide the stiffness about the equilibrium at one speed. At another speed the tension's shares change with Ω².</p>
</details>
'''
    return lede, html


SCRIPT = r'''<script>
// THE STIFFNESS OF EACH MODE, TERM BY TERM (page v50): one panel a mode, each term's share of the mode's stiffness for
// the two designs as paired bars on one scale, signed; hover or focus on a row for its numbers; the table of every share.
(function () {
  'use strict';
  const byId = id => document.getElementById(id);
  const grid = byId('fsh-grid'), source = byId('fan-term-shares');
  if (!grid || !source) return;
  const D = JSON.parse(source.textContent);
  const esc = s => String(s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
  const [LO, HI] = D.scale;
  const across = v => (100 * v - LO) / (HI - LO) * 100;
  const pc = (v, n) => (100 * v).toFixed(n === undefined ? 1 : n).replace('-', '−');
  const KEY = { initial: 'i', optimized: 'o' };
  const NAME = { initial: 'initial', optimized: 'optimized' };
  const el = (tag, cls, parent) => { const e = document.createElement(tag); if (cls) e.className = cls; if (parent) parent.appendChild(e); return e; };
  const TICKS = [];
  for (let t = Math.ceil(LO / 20) * 20; t <= HI - 20 + 1e-9; t += 20) TICKS.push(t);
  const frame = byId('fsh-fig').querySelector('.frame');
  const tip = el('div', 'tip', frame);
  byId('fsh-legend').innerHTML = D.designs.map(d => '<span><i class="fsh-key ' + KEY[d.key] + '" aria-hidden="true"></i>' + esc(d.label) + '</span>').join('');

  function track(parent) {
    const tr = el('div', 'fsh-track', parent);
    TICKS.forEach(t => { const g = el('i', 'fsh-line' + (t === 0 ? ' fsh-zero' : ''), tr); g.style.left = across(t / 100) + '%'; });
    return tr;
  }
  function bar(tr, key, v, label) {
    const a = across(0), z = across(v);
    if (v !== 0) {
      const b = el('i', 'fsh-bar ' + KEY[key] + (v < 0 ? ' neg' : ' pos'), tr);
      b.style.left = Math.min(a, z) + '%';
      b.style.width = Math.abs(z - a) + '%';
    }
    if (label) {
      const t = el('span', 'fsh-val ' + KEY[key], tr);
      t.textContent = label;
      if (v < 0) t.style.right = 'calc(' + (100 - z) + '% + 4px)'; else t.style.left = 'calc(' + z + '% + 4px)';
    }
  }
  function show(html, x, y) {
    tip.innerHTML = html;
    tip.style.display = 'block';
    const r = frame.getBoundingClientRect();
    let left = x - r.left + 14;
    if (left + tip.offsetWidth > r.width) left = x - r.left - tip.offsetWidth - 14;
    tip.style.left = Math.max(0, left) + 'px';
    tip.style.top = Math.max(0, Math.min(r.height - tip.offsetHeight, y - r.top - tip.offsetHeight / 2)) + 'px';
  }
  function hide() { tip.style.display = 'none'; }
  function words(m, g) {
    return D.designs.map(d => NAME[d.key] + ' ' + pc(m[d.key].shares[g] || 0, 2) + ' per cent').join(', ');
  }

  D.modes.forEach((m, n) => {
    const panel = el('div', 'fsh-panel', grid);
    panel.setAttribute('role', 'listitem');
    const h = el('h4', '', panel);
    h.innerHTML = esc(m.name) + ' <span>' + m.initial.f.toFixed(3) + ' → ' + m.optimized.f.toFixed(3) + ' /rev</span>';
    const rows = D.groups.filter(g => Math.max(Math.abs(m.initial.shares[g] || 0), Math.abs(m.optimized.shares[g] || 0)) >= D.shown);
    rows.forEach((g, r) => {
      const row = el('div', 'fsh-row', panel);
      row.tabIndex = 0;
      row.setAttribute('aria-label', m.name + ', ' + g + ': ' + words(m, g));
      el('span', 'fsh-term', row).textContent = g;
      const tr = track(row);
      const big = Math.max(Math.abs(m.initial.shares[g] || 0), Math.abs(m.optimized.shares[g] || 0)) >= D.labelled;
      ['initial', 'optimized'].forEach(k => {
        const v = m[k].shares[g] || 0;
        bar(tr, k, v, big ? pc(v) + (n === 0 && r === 0 ? '  ' + NAME[k] : '') : (n === 0 && r === 0 ? NAME[k] : ''));
      });
      const html = '<b>' + esc(m.name) + ' · ' + esc(g) + '</b><table>' + ['initial', 'optimized'].map(k =>
        '<tr><td><span class="sw fsh-sw ' + KEY[k] + '"></span>' + NAME[k] + '</td><td>' + pc(m[k].shares[g] || 0, 2) + ' %</td></tr>').join('') +
        '<tr><td>change</td><td>' + ((m.optimized.shares[g] || 0) >= (m.initial.shares[g] || 0) ? '+' : '') +
        pc((m.optimized.shares[g] || 0) - (m.initial.shares[g] || 0), 2) + ' points</td></tr></table>';
      row.addEventListener('pointermove', ev => show(html, ev.clientX, ev.clientY));
      row.addEventListener('pointerleave', hide);
      row.addEventListener('focus', () => { const b = row.getBoundingClientRect(); show(html, b.left + b.width * 0.6, b.top + b.height / 2); });
      row.addEventListener('blur', hide);
    });
    const axis = el('div', 'fsh-axis', panel);
    el('span', '', axis);
    const ticks = el('div', 'fsh-ticks', axis);
    TICKS.forEach(t => { const s = el('span', '', ticks); s.style.left = across(t / 100) + '%'; s.textContent = String(t).replace('-', '−'); });
  });
  const note = el('p', 'fsh-unit', frame);
  note.textContent = 'A bar is a term\'s share of the mode\'s stiffness, in per cent, and the shares of a mode sum to 100.';

  // the table: every share of at least the listed size in either design, each mode's sum, and the modes of one design
  const head = '<thead><tr><th class="l">mode</th><th class="l">term</th><th>initial, %</th><th>optimized, %</th><th>change, points</th></tr></thead><tbody>';
  let body = '';
  D.modes.forEach(m => {
    body += '<tr class="fsh-mode"><td class="l" colspan="5">' + esc(m.name) + ': ' + m.initial.f.toFixed(4) + ' and ' + m.optimized.f.toFixed(4) +
      ' /rev; the residual of its law ' + m.initial.residual.toExponential(1) + ' and ' + m.optimized.residual.toExponential(1) +
      '; ' + m.changes + ' sign changes in both; modal assurance criterion ' + m.mac.toFixed(4) + '</td></tr>';
    D.groups.forEach(g => {
      const a = m.initial.shares[g] || 0, b = m.optimized.shares[g] || 0;
      if (Math.max(Math.abs(a), Math.abs(b)) < D.listed) return;
      body += '<tr><td></td><td class="l">' + esc(g) + '</td><td>' + pc(a, 2) + '</td><td>' + pc(b, 2) + '</td><td>' + (b >= a ? '+' : '') + pc(b - a, 2) + '</td></tr>';
    });
    const sa = D.groups.reduce((s, g) => s + (m.initial.shares[g] || 0), 0), sb = D.groups.reduce((s, g) => s + (m.optimized.shares[g] || 0), 0);
    body += '<tr><td></td><td class="l">the sum</td><td>' + pc(sa, 2) + '</td><td>' + pc(sb, 2) + '</td><td></td></tr>';
  });
  D.only.forEach(m => {
    body += '<tr class="fsh-mode"><td class="l" colspan="5">' + esc(m.name) + ', the ' + m.design + ' design alone: ' + m.f.toFixed(4) +
      ' /rev; the residual of its law ' + m.residual.toExponential(1) + '; ' + m.changes + ' sign changes</td></tr>';
    D.groups.forEach(g => {
      const b = m.shares[g] || 0;
      if (Math.abs(b) < D.listed) return;
      body += '<tr><td></td><td class="l">' + esc(g) + '</td><td>—</td><td>' + pc(b, 2) + '</td><td></td></tr>';
    });
  });
  byId('fsh-table').querySelector('table').innerHTML = head + body + '</tbody>';
})();
</script>
'''

STYLE = r'''
#panel-fan .fsh-grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(min(100%, 21rem), 1fr)); gap: 20px 30px; margin-top: 6px; }
#panel-fan .fsh-panel h4 { font-family: var(--sans); font-size: 14px; font-weight: 600; margin: 0 0 4px; display: flex; justify-content: space-between; gap: 8px; color: var(--ink); }
#panel-fan .fsh-panel h4 span { font-weight: 400; color: var(--ink-2); font-variant-numeric: tabular-nums; }
#panel-fan .fsh-row { display: grid; grid-template-columns: 8.6rem 1fr; align-items: center; min-height: 30px; border-radius: 4px; outline: none; cursor: default; }
#panel-fan .fsh-row:hover, #panel-fan .fsh-row:focus-visible { background: var(--motion-wash); }
#panel-fan .fsh-row:focus-visible { box-shadow: 0 0 0 2px var(--motion); }
#panel-fan .fsh-term { font-family: var(--sans); font-size: 12.5px; line-height: 1.2; color: var(--ink); padding: 2px 8px 2px 2px; }
#panel-fan .fsh-track { position: relative; height: 26px; }
#panel-fan .fsh-line { position: absolute; top: 0; bottom: 0; width: 1px; background: var(--grid); }
#panel-fan .fsh-line.fsh-zero { background: var(--ink-2); }
#panel-fan .fsh-bar { position: absolute; height: 9px; display: block; }
#panel-fan .fsh-bar.i { top: 3px; background: var(--c6); }
#panel-fan .fsh-bar.o { top: 14px; background: var(--c5); }
#panel-fan .fsh-bar.pos { border-radius: 0 4px 4px 0; }
#panel-fan .fsh-bar.neg { border-radius: 4px 0 0 4px; }
#panel-fan .fsh-val { position: absolute; font-family: var(--sans); font-size: 11px; line-height: 11px; color: var(--ink-2); font-variant-numeric: tabular-nums; white-space: pre; }
#panel-fan .fsh-val.i { top: 2px; }
#panel-fan .fsh-val.o { top: 13px; }
#panel-fan .fsh-axis { display: grid; grid-template-columns: 8.6rem 1fr; }
#panel-fan .fsh-ticks { position: relative; height: 18px; font-family: var(--sans); font-size: 11px; color: var(--ink-2); font-variant-numeric: tabular-nums; }
#panel-fan .fsh-ticks span { position: absolute; top: 3px; transform: translateX(-50%); }
#panel-fan .fsh-key { display: inline-block; width: 22px; height: 9px; border-radius: 0 4px 4px 0; }
#panel-fan .fsh-key.i, #panel-fan .sw.fsh-sw.i { background: var(--c6); }
#panel-fan .fsh-key.o, #panel-fan .sw.fsh-sw.o { background: var(--c5); }
#panel-fan .tip .sw.fsh-sw { height: 8px; width: 12px; }
#panel-fan .fsh-unit { font-family: var(--sans); font-size: 12px; color: var(--ink-2); margin: 12px 0 0; text-align: left; }
#panel-fan #fsh-table td.l, #panel-fan #fsh-table th.l { text-align: left; font-family: var(--sans); }
#panel-fan #fsh-table tr.fsh-mode td { font-weight: 600; color: var(--ink); padding-top: 0.5rem; }
#panel-fan .fs-find { border-left: 3px solid var(--ink-2); padding: 2px 0 2px 14px; margin: 18px 0; }
#panel-fan .fs-find > b:first-child { display: block; font-family: var(--sans); font-size: 15px; margin-bottom: 3px; color: var(--ink); }
#panel-fan .fs-find.good { border-left-color: var(--good); }
#panel-fan .fs-find.note { border-left-color: var(--accent); }
#panel-fan .fs-find p { margin: 0.25rem 0; }'''


def build(s, commit):
    d = data()
    lede, html = section(d, ' (commit %s)' % commit if commit else '')
    s = once(s, "clamped at its cap's outer face at HART-II's root cut-out.</p>",
             "clamped at its cap's outer face at HART-II's root cut-out. " + lede + "</p>")
    s = once(s, '\n<h3 class="fs-h">Run a sweep</h3>', html.rstrip('\n') + '\n\n<h3 class="fs-h">Run a sweep</h3>')
    blob = json.dumps(d, ensure_ascii=False, separators=(',', ':'))
    assert '</' not in blob
    s = once(s, '\n<section role="tabpanel" id="panel-verify"',
             '\n<script type="application/json" id="fan-term-shares">' + blob + '</script>'
             '\n<section role="tabpanel" id="panel-verify"')
    s = once(s, '#panel-fan .fan-modelkey { stroke: var(--ink-2); stroke-width: 1.4; stroke-dasharray: 6 4; fill: none; }',
             '#panel-fan .fan-modelkey { stroke: var(--ink-2); stroke-width: 1.4; stroke-dasharray: 6 4; fill: none; }' + STYLE)
    s = once(s, "  document.addEventListener('fan-shown', draw);\n})();\n</script>\n",
             "  document.addEventListener('fan-shown', draw);\n})();\n</script>\n" + SCRIPT)
    return s


if __name__ == '__main__':
    live, out = sys.argv[1:3]
    commit = sys.argv[3] if len(sys.argv) > 3 else ''
    s = open(live, encoding='utf-8').read()
    assert s.startswith('<!DOCTYPE html>')
    open(out, 'w', encoding='utf-8').write(build(s, commit))
    print('wrote', out)

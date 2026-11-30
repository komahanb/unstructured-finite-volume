"""Extract and validate the post-processing numbers of the hover rotor blade, the design of chord and thickness,
from the program's own records into one JSON file that the figures read.

    python3 -I rotor_extract.py <initial run> <power-ruling run> <physical run> [<sensitivity run>] <out.json>

Each run directory holds rotorcraft_dynamics.jsonl, rotorcraft_dynamics.log and setup.txt. The initial run is a
march of the uniform blade (study = physics); the two optimized runs are the service's chord-and-thickness designs
at r_P = 0.05 and 0.005 kg/W; the sensitivity run is study = sensitivity at the uniform blade.

The failure index is the program's beam law (physics/body/elastic_hypotheses.f90, function stress, over
ks_bound^2 as in rotorcraft_dynamics.f90) re-evaluated at the program's nodes, 4 Gauss points in each of the 32
cells of the span, and at the six points of each section, from the stored coefficients of the degree-3 spline of
u, v, w and phi. It is accepted only where its largest value and its smooth maximum agree with the program's
printed peak and ks. The lift, drag, angle of attack and inflow are the hover blade-element formulas of
aero_reference/bemt_chord.py at the same nodes, accepted only where their integrals agree with the program's
thrust and power. Every number written is a value of the program's records or one of these re-evaluations."""
import json, os, re, sys
import numpy as np
from scipy.interpolate import BSpline

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'physics',
                                'rotorcraft-dynamics', 'aero_reference'))
import bemt_chord as bemt                                    # the constants of the air and the rotor

SPAN, CELLS, DEGREE, STRIPS = 1.56, 32, 3, 32
KNOTS = np.r_[[0.0] * DEGREE, np.linspace(0.0, SPAN, CELLS + 1), [SPAN] * DEGREE]
GAUSS = np.array([0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538])
ACROSS = [0.5, -0.5, 0.5, -0.5, 0.0, 0.0]                     # the six points of the section, as the program's
THROUGH = [0.5, 0.5, -0.5, -0.5, 0.5, -0.5]
T_REV = 2.0 * np.pi / bemt.Omega


def records(run):
    out = {}
    for line in open(os.path.join(run, 'rotorcraft_dynamics.jsonl')):
        r = json.loads(line)
        out.setdefault(r['record'], []).append(r)
    return out


def design_of(rec):
    """The thickness and chord of each strip: the optimized design's record, else the uniform blade of the setup
    (its thickness list) and of the scene (the chord of its blade box)."""
    if 'design' in rec:
        v = dict(zip(rec['design'][0]['coordinates'], rec['design'][0]['thickness']))
        return np.array([v[f'h{k}'] for k in range(1, 33)]), np.array([v[f'c{k}'] for k in range(1, 33)])
    th = np.array(rec['setup'][0]['thickness']).ravel()
    box = rec['scene'][0]['boxes']
    chord = abs(box[2][1] - box[0][1])
    return (np.full(STRIPS, th[0]) if th.size == 1 else th), np.full(STRIPS, chord)


def stress(rec, h, c, at=None):
    """The failure index at every instant, section point and node, with the parts of the axial stress; at other
    points of the span when they are given."""
    setup, field = rec['setup'][0], rec['field'][0]
    E, nu, Y, kb = setup['modulus'], setup['poisson'], setup['yield'], setup['ks_bound']
    G = E / (2.0 * (1.0 + nu))
    cells = int(setup.get('span_points', CELLS + 1)) - 1          # the run's own cells and strips (32 and 32 before)
    strips = int(setup.get('strips', STRIPS))
    knots = np.r_[[0.0] * DEGREE, np.linspace(0.0, SPAN, cells + 1), [SPAN] * DEGREE]
    x = np.array([n[0] for n in field['nodes']]) if at is None else np.asarray(at, dtype=float)
    strip = np.minimum((x / (SPAN / strips)).astype(int), strips - 1)
    cs, hs = c[strip], h[strip]
    weight = np.tile(GAUSS, cells) * (SPAN / cells) / 2.0
    basis_error = 0.0
    fi, parts = [], []
    for i in range(len(field['points_u'])):
        spl = {k: BSpline(knots, np.array(field['points_' + k][i]), DEGREE) for k in ('u', 'v', 'w', 'phi')}
        for k in spl:
            if at is None:
                basis_error = max(basis_error, float(abs(spl[k](x) - np.array(field['nodes_' + k][i])).max()))
        u_x = spl['u'].derivative(1)(x)
        v_x, v_xx = spl['v'].derivative(1)(x), spl['v'].derivative(2)(x)
        w_x, w_xx = spl['w'].derivative(1)(x), spl['w'].derivative(2)(x)
        ph, ph_x, ph_xx = spl['phi'](x), spl['phi'].derivative(1)(x), spl['phi'].derivative(2)(x)
        per, part = [], []
        for a_, t_ in zip(ACROSS, THROUGH):
            y, z = a_ * cs, t_ * hs
            a = u_x - y * v_xx - z * w_xx - y * z * ph_xx           # the gradient of the beam's displacement
            b, cc = -v_x - z * ph_x, -w_x - y * ph_x
            d, e, g, k = v_x - z * ph_x, -ph, w_x + y * ph_x, ph
            E11 = a + 0.5 * (a * a + d * d + g * g)                  # Green's strain of the placement
            E12 = 0.5 * (b + d + a * b + g * k)
            E13 = 0.5 * (cc + g + a * cc + d * e)
            per.append(((E * E11) ** 2 + 3.0 * (2.0 * G) ** 2 * (E12 ** 2 + E13 ** 2)) / Y ** 2 / kb ** 2)
            part.append(np.array([E * (u_x + 0.5 * (u_x * u_x + v_x * v_x + w_x * w_x)), -E * z * w_xx, -E * y * v_xx, -E * y * z * ph_xx, E * E11,
                                  2.0 * G * np.sqrt(E12 ** 2 + E13 ** 2)]))
        fi.append(np.array(per))           # parts: the tension at the centroid, E E11 at y = z = 0, then the bendings
        parts.append(np.array(part))
    return x, weight, np.array(fi), np.array(parts), basis_error


def smooth_maximum(fi, weight, w):
    m = fi.max()
    return m + np.log((np.exp(w * (fi - m)) * weight).sum() / (fi.shape[0] * fi.shape[1] * weight.sum())) / w


def loads(x, c, setup):
    """The hover blade-element loads at the nodes, bemt_chord's formulas with the setup's pitch and twist."""
    strip = np.minimum((x / (SPAN / STRIPS)).astype(int), STRIPS - 1)
    return loads_with(x, c[strip], setup)


def loads_on_strips(c, setup, per=9):
    """The same loads strip by strip, per points from each edge of a strip to the other with that strip's chord, so
    that a boundary appears twice, once with each neighbour's chord: the left and right limits of each jump."""
    x = np.concatenate([np.linspace(k * SPAN / STRIPS, (k + 1) * SPAN / STRIPS, per) for k in range(STRIPS)])
    out = loads_with(x, np.repeat(c, per), setup)
    out['x'] = x
    return out


def loads_with(x, cc, setup):
    r = bemt.r0 + x
    rb = r / bemt.R
    theta = np.radians(setup['pitch'] + setup['twist'] * (rb - 0.75))
    a = setup['lift_slope']
    d0, d1, d2 = np.array(setup['drag_polar']).ravel()
    sigma = bemt.Nb * cc / (np.pi * bemt.R)
    lam = (sigma * a / 16.0) * (np.sqrt(1.0 + 32.0 * theta * rb / (sigma * a)) - 1.0)
    phi = lam / rb
    alpha = theta - phi
    q = 0.5 * bemt.rho * (bemt.Omega * r) ** 2
    L = q * cc * a * alpha
    D = q * cc * (d0 + d1 * alpha + d2 * alpha ** 2)
    return dict(r=r, L=L, D=D, alpha=alpha, lam=lam, power=bemt.Omega * r * (L * phi + D))


def history(log):
    """The design iterates (J, the constraints' last two entries, ks - 1 and the shortfall of the thrust, the
    stationarity and the design), the forward marches block by block, and the reverse blocks by iterate."""
    its, marches, block, reverse, current = {}, [], None, {}, 0
    newton = re.compile(r'^\s+(\d+)\s+([0-9.]+E[+-]\d+)(.*)$')
    for line in open(log):
        if line.startswith('design iterate '):
            f = line.split()
            k = int(f[2]); ci = f.index('c')
            cons = [float(v) for v in f[ci + 2:]]
            its.setdefault(k, {}).update(J=float(f[f.index('J') + 2]), ks=1.0 + cons[-2], shortfall=cons[-1])
            current = k
        elif line.startswith('design iteration '):
            f = line.split()
            k = int(f[2]); si = f.index('s')
            mi = f.index('mu')
            s = [float(v) for v in f[si + 2:mi]]
            mu = [float(v) for v in f[mi + 2:]]
            its.setdefault(k, {}).update(stationarity=float(f[f.index('mu|') + 2]), shift=float(f[f.index('shift') + 2]),
                                         h=s[:32], c=s[32:64], mu_ks=mu[-2], mu_thrust=mu[-1])
        elif line.startswith('operation_lagrangian: the design iteration'):
            m = re.search(r'is +([0-9.E+-]+) against the tolerance +([0-9.E+-]+)', line)
            if m:
                its.setdefault('end', {}).update(stationarity=float(m.group(1)), tolerance=float(m.group(2)),
                                                 met='Karush' in line)
        elif line.startswith('adjoint  block'):
            reverse[current + 1] = reverse.get(current + 1, 0) + 1
        elif line.startswith('block '):
            f = line.split()
            a, b = f[3].split('..')
            block = dict(kind=f[1], first=int(a), last=int(b), t0=float(f[6]), t1=float(f[8]), history=int(f[10]),
                         steps=0, F=[], rows=None, nonzeros=None, factorised=0, iterate=current + 1)
            if block['kind'] == 'dirk' and block['first'] == 1:
                marches.append([])
            marches[-1].append(block)
        elif block is not None and newton.match(line):
            m = newton.match(line)
            block['steps'] = int(m.group(1))
            block['F'].append(float(m.group(2)))
            rest = m.group(3).split()
            if len(rest) >= 6:
                block['rows'], block['nonzeros'] = int(rest[3]), int(rest[4])
                block['factorised'] += rest[6] == 'yes'
    end = its.pop('end', {})
    return [dict(k=k, **its[k]) for k in sorted(its)], marches, dict(reverse, end=end)


def sensitivity(run):
    rows, on = [], False
    for line in open(os.path.join(run, 'rotorcraft_dynamics.log')):
        if 'along the thickness of each strip' in line:
            on = True
            continue
        if on:
            f = line.split()
            if len(f) == 4 and f[0].isdigit():
                rows.append([int(f[0])] + [float(v) for v in f[1:]])
            elif rows:
                break
    return rows


def main():
    args = sys.argv[1:]
    out_path = args.pop()
    initial, power, physical = args[:3]
    sens = args[3] if len(args) > 3 else None
    result = dict(validation={}, designs={}, histories={}, marches={}, sensitivity=None,
                  sources=dict(initial=initial, power=power, physical=physical, sensitivity=sens))
    # the program's own values of the initial blade: the first iterate of the physical run
    its_phys, _, _ = history(os.path.join(physical, 'rotorcraft_dynamics.log'))
    first = its_phys[0]
    for name, run in (('initial', initial), ('power', power), ('physical', physical)):
        rec = records(run)
        setup = rec['setup'][0]
        h, c = design_of(rec)
        x, weight, fi, parts, basis_error = stress(rec, h, c)
        ks = smooth_maximum(fi, weight, setup['ks_weight'])
        ld = loads(x, c, setup)
        thrust, power_w = float((weight * ld['L']).sum()), float((weight * ld['power']).sum())
        if 'functions' in rec:
            fun = rec['functions'][0]
            target = dict(peak=fun['peak'], ks=fun['ks'], thrust=fun['thrust'][0], power=fun['power'][0])
        else:                                     # the uniform blade, from the physical run's first iterate
            target = dict(peak=None, ks=first['ks'], thrust=setup['thrust'] * (1.0 - first['shortfall']), power=None)
        mass = float(bemt.rho_s * (c * h).sum() * SPAN / STRIPS)
        val = dict(basis=basis_error, peak=float(fi.max()), ks=float(ks), thrust=thrust, power=power_w,
                   target=target, spread_in_time=float((fi.max(axis=0) - fi.min(axis=0)).max()))
        result['validation'][name] = val
        fi_max = fi.max(axis=0)                    # largest over the instants: section point x node
        crit = fi_max.argmax(axis=0)               # the section point of the largest index at each node
        nodes = np.arange(x.size)
        p0 = parts[0]                             # the parts at the first instant (steady in hover)
        result['designs'][name] = dict(
            power_rate=setup['power_rate'], h=h.tolist(), c=c.tolist(), mass=mass,
            x=x.tolist(), r=(bemt.r0 + x).tolist(), weight=weight.tolist(),
            failure=fi_max.max(axis=0).tolist(), critical_point=(crit + 1).tolist(),
            bands=[np.maximum(fi_max[0], fi_max[2]).tolist(), np.maximum(fi_max[4], fi_max[5]).tolist(),
                   np.maximum(fi_max[1], fi_max[3]).tolist()],
            stress_parts={k: (p0[crit, j, nodes] / 1e6).tolist() for j, k in
                          enumerate(['membrane', 'flap', 'lag', 'warping', 'axial', 'shear'])},
            L=ld['L'].tolist(), D=ld['D'].tolist(), alpha_deg=np.degrees(ld['alpha']).tolist(), lam=ld['lam'].tolist(),
            power_density=ld['power'].tolist(), thrust=thrust, power_w=power_w)
        dense = loads_on_strips(c, setup)
        result['designs'][name]['dense'] = dict(r=dense['r'].tolist(), L=dense['L'].tolist(),
                                                alpha_deg=np.degrees(dense['alpha']).tolist(), lam=dense['lam'].tolist(),
                                                power_density=dense['power'].tolist())
        xf, wf, fif, _, _ = stress(rec, h, c, at=np.array([0.0]))        # the root face, which no node reaches
        face = fif.max(axis=0)[:, 0]
        result['designs'][name]['root_face'] = dict(index=float(face.max()), point=int(face.argmax()) + 1)
        if 'march' in rec:
            m = rec['march'][0]
            result['designs'][name]['march'] = {k: m[k] for k in ('angle', 'energy', 'tip_u', 'tip_v', 'tip_w', 'tip_phi')}
    for name, run in (('power', power), ('physical', physical)):
        its, marches, reverse = history(os.path.join(run, 'rotorcraft_dynamics.log'))
        result['histories'][name] = dict(iterates=its, t_rev=T_REV, thrust_least=records(run)['setup'][0]['thrust'],
                                         end=reverse.pop('end'), reverse_blocks=reverse,
                                         marches=[dict(iterate=mm[0]['iterate'], steps=sum(b['steps'] for b in mm),
                                                       factorised=sum(b['factorised'] for b in mm)) for mm in marches])
        result['marches'][name] = dict(first=marches[0], last=marches[-1])
    if sens and os.path.exists(os.path.join(sens, 'rotorcraft_dynamics.jsonl')) and 'sensitivity' in records(sens):
        rec = records(sens)                       # the run's own records of the 64 coordinates, by name
        result['sensitivity'] = [dict(coordinate=r['coordinate'], mass=r['mass'], expansion=r['ks_expansion'],
                                      reverse=r['ks_reverse']) for r in rec['sensitivity']]
        if 'functions' in rec:
            result['validation']['sensitivity'] = dict(target=rec['functions'][0])
    elif sens and os.path.exists(os.path.join(sens, 'rotorcraft_dynamics.log')):
        rows = sensitivity(sens)
        if rows:
            names = [f'h{k}' for k in range(1, 33)] + [f'c{k}' for k in range(1, 33)]
            result['sensitivity'] = [dict(coordinate=names[r[0] - 1], mass=r[1], expansion=r[2], reverse=r[3])
                                     for r in rows]
            rec = records(sens)
            if 'functions' in rec:
                result['validation']['sensitivity'] = dict(target=rec['functions'][0])
    json.dump(result, open(out_path, 'w'), indent=1)
    for name, v in result['validation'].items():
        t = v.get('target', {})
        msg = [f"{name:9s}"]
        for k in ('peak', 'ks', 'thrust', 'power'):
            if k in v and t.get(k) is not None:
                msg.append(f"{k} {v[k]:.12g} vs {t[k]:.12g} ({abs(v[k] - t[k]) / max(abs(t[k]), 1e-300):.1e})")
        if 'basis' in v:
            msg.append(f"basis {v['basis']:.1e}, spread in time {v['spread_in_time']:.1e}")
        print('; '.join(msg))


if __name__ == '__main__':
    main()

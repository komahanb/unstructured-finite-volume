"""HART-II's baseline case (BL): a run's elastic twist along the span and its internal moments against DLR's measured
blade motion and blade 1's strain gauges.

    python3 -I -B hart_blade_measurements.py RECORD BLADE_MOTION_DIR

RECORD is a run's record of every instant, rotorcraft_dynamics.jsonl or the same gzipped, named by its directory,
and BLADE_MOTION_DIR the directory Blade_Motion_Measured of DLR's blade motion data (blade_motion_data.zip of the
HART-II workshop's data). Over the record's last revolution, with the beams' mean at each blade's own azimuths, the
script states

  1. the twist along the span against tors.BL, DLR's elastic torsion of each blade at 18 radii from 0.229R to
     0.996R and 23 azimuths, 999 where it has no data: at each radius the model less the blade, averaged over the
     blade's azimuths with data, for each blade and the four blades' average, from the hub (the control spring's
     twist included) and relative to the bearing;
  2. the twist accumulated from r/R 0.32 and 0.41 to the tip, 0.996, which neither the root's reference nor the
     control spring enters: the model less the blade at the azimuths where the blade has both radii, its mean and
     the harmonics of each;
  3. the oscillation of the twist at r/R 0.41, 0.635 and 0.996: each blade's mean and first two harmonics by least
     squares over its azimuths with data, and the model's over the revolution, from the hub and relative to the
     bearing;
  4. blade 1's strain gauges, sg-b1-BL.dat (256 points a revolution: lag moments at 0.14R and 0.17R, flap moments at
     0.15R, 0.17R and 0.19R, the torsion moment at 0.33R), against the beams' GJ phi_x, EI_f kappa_f and
     -EI_l kappa_l at the same radii, with GJ, EI_f and EI_l of the stations and the curvatures turned into the
     section's axes by the pretwist, the setting's pitch and the twist. The file does not state the gauges' signs.
     The flap and the torsion are taken as up and nose up, and the lag as positive back, the sign that DLR's lag.BL
     states for the lag's deflection ("Lag positive") and the one under which blade 1's tip lag (lag_tip.BL) and
     its root lag moment have nearly the same phase of the first harmonic, 198 and 188 deg, as a blade bent in its
     first lag mode has; the model's v is positive toward the leading edge, so that its lag moment, positive back,
     is -EI_l kappa_l. The gauges' means include their zeroing, which the file does not state;
  5. the tip's lag back at 0.996R against lag_tip.BL (100 y/R, lag positive): each blade's mean and first two
     harmonics over its azimuths with data, and the beams' mean of -v over the revolution;
  6. the bending's twisting moment -(EI_l - EI_f) kappa_f kappa_l of the mean curvatures, from DLR's flap.BL (z up)
     and lag.BL (lag positive) and from the beams at the same 18 radii, each the same way: at each radius each
     blade's mean is the constant of a fit of the mean and two harmonics over its azimuths with data (at least 7),
     the four blades averaged; the mean deflections along the span are fitted by a polynomial of degree 3 to 6,
     differentiated twice and turned into the section's axes by the collective at 0.75R (DLR's 3.80 deg, the run's
     own), the stations' pretwist and the mean twist (tors.BL's, the beams'), v toward the leading edge. A constant
     or linear offset of a reference, as of the lag's, drops out of the curvature. The moment is integrated from
     0.229R to the tip by the trapezoids.

The twist of a beam at a radius is the cubic through the four nodes of its element, as the record stores them; its
rate and the curvatures are that cubic's derivatives.
"""
import gzip
import json
import math
import sys
from pathlib import Path

import numpy as np

record, directory = Path(sys.argv[1]), Path(sys.argv[2])
R = 2.0

# the record: its setup, the beams' fields and nodes, and the azimuth at each instant
fields, loads, angle = {}, {}, None
with (gzip.open(record, 'rt') if record.suffix == '.gz' else open(record)) as f:
    setup = json.loads(f.readline())
    for line in f:
        head = line[:40]
        if '"record":"field"' in head or '"record":"loads"' in head or '"record":"pitch"' in head:
            r = json.loads(line)
            if r['record'] == 'pitch':
                angle = np.radians(np.array(r['angle'], dtype=float))
            else:
                (fields if r['record'] == 'field' else loads)[r['blade']] = r


def num(key):
    return float(setup[key][0] if isinstance(setup[key], list) else setup[key])


def entry(key):
    value = setup.get(key, '')
    return str(value[0] if isinstance(value, list) else value).strip()


root, tip, bearing = num('root'), num('tip'), num('bearing')
pitch, cyclic_cosine, cyclic_sine = num('pitch'), num('cyclic_cosine'), num('cyclic_sine')
steps = int(float(setup['intervals'][0][3]))
twisted = entry('elastic_twist') == 'yes'
stations = np.array([[float(v) for v in row] for row in setup['stations']])
columns = ['radius', 'mass', 'axial', 'flap', 'lag', 'torsion', 'flapwise', 'edgewise', 'offset', 'pretwist']


def station(name, radius):
    return float(np.interp(radius, stations[:, 0], stations[:, columns.index(name)]))


abscissae, _ = np.polynomial.legendre.leggauss(4)
inverse = np.linalg.inv(np.vander(abscissae, 4, increasing=True))


def cubic(blade, radius):
    """The element of the beam that contains the radius, and the rows that give the cubic's value, slope and curvature
    there from the element's four nodes."""
    groups = np.array(loads[blade]['nodes'], dtype=float).ravel().reshape(-1, 4)
    x = radius - root
    e = int(np.clip(np.searchsorted(groups[:, 3], x), 0, len(groups) - 1))
    half = (groups[e, 3] - groups[e, 0]) / (abscissae[3] - abscissae[0])
    s = (x - (groups[e, 3] + groups[e, 0]) / 2) / half
    return e, (np.array([1, s, s * s, s**3]) @ inverse, np.array([0, 1, 2 * s, 3 * s * s]) @ inverse / half,
               np.array([0, 0, 2, 6 * s]) @ inverse / half**2)


def last_revolution(blade):
    n = len(fields[blade]['nodes_phi'])
    return range(n - steps, n)


def azimuths(blade):
    """The beam's azimuth at each instant of the last revolution, in degrees, 0 aft."""
    return np.array([math.degrees(angle[i] + math.radians(float(blade))) % 360 for i in last_revolution(blade)])


def twist(radii):
    """For each beam: its azimuths, its twist at the radii (degrees) and at the bearing, over the last revolution."""
    out = {}
    for blade, field in fields.items():
        rows = [cubic(blade, r) for r in list(radii) + [bearing]]
        values = np.array([[math.degrees(float(np.asarray(field['nodes_phi'][i], dtype=float)[4 * e:4 * e + 4]
                                               @ basis[0])) for e, basis in rows] for i in last_revolution(blade)])
        out[blade] = (azimuths(blade), values[:, :-1], values[:, -1])
    return out


def beams_at(model, points, reference):
    """The beams' mean twist at the azimuths points, at every radius, from the hub or relative to the bearing."""
    rows = []
    for psi, values, at_bearing in model.values():
        v = values - (at_bearing[:, None] if reference == 'bearing' else 0.0)
        order = np.argsort(psi)
        rows.append(np.stack([np.interp(points, psi[order], v[order, j], period=360) for j in range(v.shape[1])], 1))
    return np.mean(rows, 0)


def harmonics(psi, values):
    """Mean, and amplitude and phase (degrees) of the first two harmonics, by least squares over the points."""
    a = np.radians(psi)
    c = np.linalg.lstsq(np.stack([np.ones_like(a), np.cos(a), np.sin(a), np.cos(2 * a), np.sin(2 * a)], 1), values,
                        rcond=None)[0]
    return (c[0], math.hypot(c[1], c[2]), math.degrees(math.atan2(c[2], c[1])) % 360, math.hypot(c[3], c[4]),
            math.degrees(math.atan2(c[4], c[3])) % 360)


def form(h):
    return f'mean {h[0]:+.3f}, 1/rev {h[1]:.3f} at {h[2]:3.0f}, 2/rev {h[3]:.3f} at {h[4]:3.0f}'


# DLR's torsion along the span, blade by blade: rows of the azimuth and the 18 radii's values
measured, current, radii = {}, None, None
for line in open(directory / 'tors.BL', encoding='latin-1'):
    words = line.split()
    if not words:
        continue
    if line.startswith('#'):
        if 'blade' in line and 'motion' in line:
            current = int(words[-1])
            measured[current] = []
        continue
    try:
        values = [float(w) for w in words]
    except ValueError:
        continue
    if len(values) == 18:
        radii = np.array(values)
    elif len(values) == 19 and current is not None:
        measured[current].append(values)
measured = {b: np.array(rows) for b, rows in measured.items()}
model = twist(radii * R)
print(f'run {record.resolve().parent.name}: the last revolution of {steps} steps, {len(fields)} beams, elastic twist '
      f'{"yes" if twisted else "no"}; DLR\'s Blade_Motion_Measured, blades {sorted(measured)}')

print('\n1. the twist along the span, deg: the model less the blade, averaged over the blade\'s azimuths with data')
print('   r/R     ' + ' '.join(f'{r:6.3f}' for r in radii))
for reference, label in (('hub', 'from the hub'), ('bearing', 'relative to the bearing')):
    print(f'   {label}:')
    differences = []
    for b, rows in sorted(measured.items()):
        have = rows[:, 1:] < 900
        d = np.where(have, beams_at(model, rows[:, 0] % 360, reference) - rows[:, 1:], np.nan)
        differences.append(np.nanmean(d, 0))
        print(f'   blade {b}  ' + ' '.join(f'{v:+6.2f}' for v in differences[-1]))
    print('   average  ' + ' '.join(f'{v:+6.2f}' for v in np.mean(differences, 0)))
print('   the measured mean over each blade\'s azimuths with data, and their number:')
for b, rows in sorted(measured.items()):
    have = rows[:, 1:] < 900
    print(f'   blade {b}  ' + ' '.join(f'{v:+6.2f}' for v in np.nanmean(np.where(have, rows[:, 1:], np.nan), 0))
          + '   (' + ' '.join(str(c) for c in have.sum(0)) + ')')

print('\n2. the twist accumulated outboard, deg: the tip (0.996) less an inner radius, at the azimuths where the '
      'blade has both; the model at the same azimuths')
outer = int(np.argmin(np.abs(radii - 0.996)))
for inner_radius in (0.320, 0.410):
    inner = int(np.argmin(np.abs(radii - inner_radius)))
    print(f'   from r/R {radii[inner]:.3f}:')
    differences = []
    for b, rows in sorted(measured.items()):
        both = (rows[:, 1 + outer] < 900) & (rows[:, 1 + inner] < 900)
        psi = rows[both, 0] % 360
        blade_accumulated = rows[both, 1 + outer] - rows[both, 1 + inner]
        m = beams_at(model, psi, 'hub')
        model_accumulated = m[:, outer] - m[:, inner]
        differences.append(np.mean(model_accumulated - blade_accumulated))
        print(f'   blade {b} ({both.sum()} azimuths): measured {form(harmonics(psi, blade_accumulated))}; model '
              f'{form(harmonics(psi, model_accumulated))}; model less measured {differences[-1]:+.3f}')
    print(f'   the four blades\' average of the model less measured: {np.mean(differences):+.3f}')

print('\n3. the oscillation of the twist, deg: each blade over its azimuths with data, the model over the revolution')
grid = np.arange(0, 360, 1.0)
for target in (0.410, 0.635, 0.996):
    j = int(np.argmin(np.abs(radii - target)))
    print(f'   r/R {radii[j]:.3f}:')
    for b, rows in sorted(measured.items()):
        have = rows[:, 1 + j] < 900
        print(f'   blade {b} ({have.sum()} azimuths): {form(harmonics(rows[have, 0] % 360, rows[have, 1 + j]))}')
    for reference, label in (('hub', 'from the hub'), ('bearing', 'relative to the bearing')):
        print(f'   model, {label}: {form(harmonics(grid, beams_at(model, grid, reference)[:, j]))}')

print('\n4. blade 1\'s strain gauges against the beams\' internal moments, N m')
blocks, block = [], None
for line in open(directory / 'sg-b1-BL.dat', encoding='latin-1'):
    if line.startswith('r/R='):
        words = line.replace(',', ' ').split()
        block = {'radius': float(words[0].split('=')[1]), 'kind': words[2], 'rows': []}
        blocks.append(block)
        continue
    try:
        p, v = (float(w) for w in line.split()[:2])
    except ValueError:
        continue
    if block is not None:
        block['rows'].append((p, v))
for block in blocks:
    radius = block['radius'] * R
    curves = []
    for blade, field in fields.items():
        e, (basis, slope, curvature) = cubic(blade, radius)
        values = []
        for i, psi in zip(last_revolution(blade), azimuths(blade)):
            nodes = {k: np.asarray(field[f'nodes_{k}'][i], dtype=float)[4 * e:4 * e + 4] for k in ('v', 'w', 'phi')}
            if block['kind'] == 'torsion':
                values.append(station('torsion', radius) * float(slope @ nodes['phi']))
                continue
            theta = math.radians(pitch + cyclic_cosine * math.cos(math.radians(psi))
                                 + cyclic_sine * math.sin(math.radians(psi)))
            alpha = math.radians(station('pretwist', radius)) + theta + (float(basis @ nodes['phi']) if twisted
                                                                         else 0.0)
            v2, w2 = float(curvature @ nodes['v']), float(curvature @ nodes['w'])
            if block['kind'] == 'flap':
                values.append(station('flap', radius) * (w2 * math.cos(alpha) - v2 * math.sin(alpha)))
            else:
                # positive back, as DLR's lag; the model's v is positive toward the leading edge
                values.append(-station('lag', radius) * (v2 * math.cos(alpha) + w2 * math.sin(alpha)))
        psi = azimuths(blade)
        order = np.argsort(psi)
        curves.append(np.interp(grid, psi[order], np.array(values)[order], period=360))
    gauge = np.array(block['rows'])
    measured_harmonics = harmonics(gauge[:, 0], gauge[:, 1])
    print(f'   {block["kind"]} moment at r/R = {block["radius"]:.2f}: blade 1 {form(measured_harmonics)}; the beams '
          f'{form(harmonics(grid, np.mean(curves, 0)))}')

print('\n5. the tip\'s lag back, mm, at r/R 0.996: each blade (lag_tip.BL, 100 y/R, lag positive) over its azimuths '
      'with data, and the beams\' mean of -v over the revolution')
lags, current = {}, None
for line in open(directory / 'lag_tip.BL', encoding='latin-1'):
    words = line.split()
    if words and words[0] == 'Blade':
        current = int(words[1])
        lags[current] = []
        continue
    try:
        p, v = float(words[0]), float(words[1])
    except (ValueError, IndexError):
        continue
    # each blade's points at -11 and 379 deg repeat those at 349 and 19 deg
    if current is not None and 0 <= p < 360:
        lags[current].append((p, 10.0 * R * v))
for b, rows in sorted(lags.items()):
    rows = np.array(rows)
    print(f'   blade {b} ({len(rows)} azimuths): {form(harmonics(rows[:, 0], rows[:, 1]))}')
curves = []
for blade, field in fields.items():
    e, (basis, _, _) = cubic(blade, 0.996 * R)
    values = [-1000.0 * float(np.asarray(field['nodes_v'][i], dtype=float)[4 * e:4 * e + 4] @ basis)
              for i in last_revolution(blade)]
    psi = azimuths(blade)
    order = np.argsort(psi)
    curves.append(np.interp(grid, psi[order], np.array(values)[order], period=360))
print(f'   model: {form(harmonics(grid, np.mean(curves, 0)))}')

print('\n6. the bending\'s twisting moment of the mean curvatures, -(EI_l - EI_f) kappa_f kappa_l, integrated from '
      'r/R 0.229 to the tip, N m: DLR\'s four blades against the beams, each fitted by a polynomial of the degree')


def span_means(name):
    """The four blades' mean at each of the 18 radii of one of DLR's files along the span."""
    rows, current = {}, None
    for line in open(directory / name, encoding='latin-1'):
        words = line.split()
        if not words:
            continue
        if line.startswith('#'):
            if 'blade' in line and 'motion' in line:
                current = int(words[-1])
                rows[current] = []
            continue
        try:
            values = [float(w) for w in words]
        except ValueError:
            continue
        if len(values) == 19 and current is not None:
            rows[current].append(values)
    means = []
    for b, data in sorted(rows.items()):
        data = np.array(data)
        row = []
        for j in range(18):
            have = data[:, 1 + j] < 900
            row.append(harmonics(data[have, 0] % 360, data[have, 1 + j])[0] if have.sum() >= 7 else np.nan)
        means.append(row)
    return np.nanmean(means, 0)


span = radii * R
measured_w, measured_v = span_means('flap.BL') / 1000.0, -span_means('lag.BL') / 1000.0
measured_twist = span_means('tors.BL')
model_v, model_w, model_twist = [], [], []
for radius in span:
    samples = {'v': [], 'w': [], 'phi': []}
    for blade, field in fields.items():
        e, (basis, _, _) = cubic(blade, radius)
        for i in last_revolution(blade):
            for k in samples:
                samples[k].append(float(np.asarray(field[f'nodes_{k}'][i], dtype=float)[4 * e:4 * e + 4] @ basis))
    model_v.append(np.mean(samples['v']))
    model_w.append(np.mean(samples['w']))
    model_twist.append(math.degrees(np.mean(samples['phi'])))
pretwist = np.array([station('pretwist', radius) for radius in span])
difference = np.array([station('lag', radius) - station('flap', radius) for radius in span])


def twisting(v, w, twist_deg, collective, degree):
    v2 = np.polynomial.Polynomial.fit(span, v, degree).deriv(2)(span)
    w2 = np.polynomial.Polynomial.fit(span, w, degree).deriv(2)(span)
    alpha = np.radians(collective + pretwist + np.asarray(twist_deg))
    flap_curvature = w2 * np.cos(alpha) - v2 * np.sin(alpha)
    lag_curvature = v2 * np.cos(alpha) + w2 * np.sin(alpha)
    moment = -difference * flap_curvature * lag_curvature
    return flap_curvature, lag_curvature, float(np.trapz(moment, span))


for degree in (3, 4, 5, 6):
    _, _, measured_total = twisting(measured_v, measured_w, measured_twist, 3.80, degree)
    _, _, model_total = twisting(np.array(model_v), np.array(model_w), model_twist, pitch, degree)
    print(f'   degree {degree}: DLR {measured_total:+.3f}, the beams {model_total:+.3f}')
kf_d, kl_d, _ = twisting(measured_v, measured_w, measured_twist, 3.80, 4)
kf_m, kl_m, _ = twisting(np.array(model_v), np.array(model_w), model_twist, pitch, 4)
print('   the curvatures of degree 4, 1/m, DLR against the beams:')
for j in (4, 8, 12, 15):
    print(f'   r/R {radii[j]:.3f}: kappa_f {kf_d[j]:+.4f} against {kf_m[j]:+.4f}, kappa_l {kl_d[j]:+.4f} against '
          f'{kl_m[j]:+.4f}; the mean flap {1000 * measured_w[j]:+.1f} against {1000 * model_w[j]:+.1f} mm')

"""The HART-II and HART-I rotors as their published data define them, beside the program's blade.

Reads DLR's rotor definition data (the zip of https://www.dlr.de/en/site/hart-ii/workshop-data-overview/rotor-definition,
extracted into its own directory) and, when given, AFDD's spreadsheet hart2_blade_input_rel2.xls of the same zip,
converted to CSV (LibreOffice: soffice --headless --convert-to csv). Prints each property beside the program's value,
checks the tables against each other, integrates the mass table in three ways, fits the program's blade
element (a lift slope and a drag polar) to DLR's NACA 23012 table at the Mach number of three quarters of the radius,
and writes everything to hart_reference.json beside this script. The frequencies of the papers are transcribed, each
with its table.

    python3 -I hart_reference.py <Rotor_Definition directory> [<bld_inp.csv>] > hart_reference.txt
"""
import csv
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# the program's defaults (rotorcraft_dynamics --describe, installed 2026-11-30 22:51:03 EST, and cbfa49e)
PROGRAM = dict(blades=4, root=0.44, tip=2.0, chord=0.121, thickness=0.02, speed=109.12, twist=-8.0, pitch=8.0,
               density=2500.0, modulus=70e9, poisson=0.3, lift_slope=5.73, drag_polar=[0.0081, -0.0216, 0.4],
               air_density=1.225, precone=0.0)

# the papers' frequencies, per revolution at the nominal speed, transcribed
PAPERS = {
    'dlr_finite_elements': dict(
        source='Kumar, Viswamurthy and Ganguli, "Correlation of helicopter rotor aeroelastic response with HART-II '
               'wind tunnel test data", Table 4, column "HART-II Result": computed by a finite element program at DLR, '
               'Omega_ref = 109.0 rad/s (Fig. 3)',
        modes={'lag 1': 0.782, 'flap 1': 1.125, 'flap 2': 2.835, 'torsion 1': 3.845, 'lag 2': 4.592, 'flap 3': 5.168}),
    'camrad_ii': dict(
        source='Lim et al., "HART-II: Prediction of blade-vortex interaction loading", 29th European Rotorcraft Forum, '
               '2003, paper 18, p. 18-3: ten nonlinear beam elements, the pitch bearing at 3.75 per cent of the radius '
               'with a control stiffness of 400 N m; the same values in AFDD\'s spreadsheet',
        modes={'lag 1': 0.78, 'flap 1': 1.11, 'torsion 1': 3.65}),
    'shake_test_torsion': dict(
        source='Lim et al. 2003, Table 2: torsion of each blade, measured without rotation and calculated from it with '
               'rotation',
        nonrotating=[3.48, 3.63, 3.61, 3.52], rotating=[3.62, 3.77, 3.74, 3.66]),
    'test': dict(
        source='Lim et al. 2003, p. 18-2, and Kumar et al., section 2 and Table 1',
        rpm=1041, hover_tip_mach=0.641, airspeed=33.0, advance_ratio=0.15, shaft_angle_deg=5.3, ct_over_sigma=0.0571),
}

# the program's uniform blade of 2 cm at 109.12 rad/s (fan_reference/term_shares.txt, initial)
PROGRAM_MODES = {'flap 1': 1.3160, 'lag 1': 2.5709, 'flap 2': 3.9110, 'flap 3': 8.6563, 'torsion 1': 9.6585,
                 'lag 2': 15.4774}


def floats(line):
    return [float(x) for x in re.findall(r'[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?', line)]


def properties(path):
    """DLR's file `properties`: a value for each named property, the name and its symbol matched whole."""
    names = {'blades': r'number of blades\s+N_b', 'radius_scaling': r'radius scaling factor\s+S\b', 'chord_scaling': r'chord scaling factor\s+S_c',
             'speed': r'nominal speed\s+Omega', 'radius': r'radius\s+R\b', 'pitch_arm': r'pitch arm length',
             'pitch_bearing': r'radius of pitch bearing', 'blade_bolt': r'radius of blade bolt\s+r_H', 'root_cutout': r'root cutout\s+r_a',
             'zero_twist': r'radius of zero twist\s+r_tw', 'chord': r'chord\s+c\b', 'tab_length': r'tab length',
             'tab_thickness': r'tab thickness', 'blade_area': r'blade area\s+A_b', 'rotor_area': r'rotor area\s+A_R',
             'solidity': r'solidity\s+sigma', 'twist': r'linear twist\s+theta_tw', 'precone': r'precone\s+beta_p',
             'blade_mass': r'blade mass\s+m_b', 'lock_number': r'lock number\s+gamma'}
    out, text = {}, open(path, errors='replace').read().replace('\r', '').split('\n')
    for key, pattern in names.items():
        hits = [ln for ln in text if re.match(pattern + r'\s+[-+]?[\d.]', ln.strip())]
        assert len(hits) == 1, (key, hits)
        out[key] = floats(re.sub(pattern, '', hits[0].strip(), count=1))[0]
    for line in text:
        if line.lower().startswith('sense of rotation'):
            out['sense'] = line.split(':', 1)[1].strip()
        if line.lower().startswith('airfoil'):
            out['airfoil'] = line.split()[-1]
    return out


def structure_hart2(path):
    """DLR's structprop-hart2: the offsets, stiffnesses and twist, then the mass and its moments, by station in m."""
    rows9, rows7 = [], []
    for line in open(path, errors='replace').read().replace('\r', '').split('\n'):
        v = floats(line)
        if line.strip() and line.strip()[0].isdigit():
            (rows9 if len(v) == 9 else rows7 if len(v) == 7 else []).append(v)
    a, b = np.array(rows9), np.array(rows7)
    assert np.allclose(a[:, 0], b[:, 0])
    return dict(station=a[:, 0].tolist(), x_cg=a[:, 1].tolist(), x_ta=a[:, 2].tolist(), x_ea=a[:, 3].tolist(),
                EA=a[:, 4].tolist(), EI_flap=a[:, 5].tolist(), EI_lag=a[:, 6].tolist(), GJ=a[:, 7].tolist(),
                twist=a[:, 8].tolist(), mass=b[:, 1].tolist(), edgewise=b[:, 2].tolist(), flapwise=b[:, 3].tolist(),
                polar=b[:, 4].tolist(), km_z=b[:, 5].tolist(), km_e=b[:, 6].tolist())


def structure_hart1(path, radius):
    """DLR's structprop-hart1: 21 stations in r/R, inertia then stiffness."""
    rows8, rows5 = [], []
    for line in open(path, errors='replace').read().replace('\r', '').split('\n'):
        s = line.strip()
        if s and (s[0].isdigit() or s[0] == '.'):
            v = floats(line)
            if len(v) == 8:
                rows8.append(v)
            elif len(v) == 5:
                rows5.append(v)
    a, b = np.array(rows8), np.array(rows5)
    assert len(a) == len(b) == 21 and np.allclose(a[:, 0], b[:, 0], atol=2e-5)
    return dict(r_over_R=a[:, 0].tolist(), station=(a[:, 0] * radius).tolist(), twist=a[:, 1].tolist(),
                mass=a[:, 2].tolist(), xi_over_R=a[:, 3].tolist(), xc_over_R=a[:, 4].tolist(), kp2=a[:, 5].tolist(),
                chord_over_R=a[:, 6].tolist(), e0_over_R=a[:, 7].tolist(), EI_flap=b[:, 1].tolist(),
                EI_lag=b[:, 2].tolist(), itheta=b[:, 3].tolist(), GJ=b[:, 4].tolist())


def afdd(path):
    """AFDD's sheet bld_inp: its scalars, its changes and its three tables."""
    rows = list(csv.reader(open(path, errors='replace')))
    scal, log, tables, section = {}, [], {}, None
    for r in rows:
        r = [c.strip() for c in r] + [''] * 6
        if re.match(r'\d\d/\d\d/\d{4}', r[0]):
            log.append(' '.join(c for c in r[:3] if c))
        for key, name in (('speed', 'Rotor Speed'), ('lock_number', 'Locke number'), ('control_spring', 'control spring'),
                          ('tab_length', 'trailing edge tab length'), ('tab_thickness', 'trailing edge tab thickness'),
                          ('blade_mass', 'blade mass'), ('precone', 'Precone angle'), ('pitch_bearing', 'pitch bearing radial location'),
                          ('twist_at_75', 'twist at 75% R'), ('twist', 'linear twist rate')):
            if r[0] == name and r[2]:
                scal[key] = float(r[2])
        if r[0] in ('flap', 'lag', 'torsion') and r[1]:
            scal['camrad_' + r[0]] = float(r[1])
        if r[0].startswith(('1. Offsets', '2. Blade Stiffness', '3. Blade Area', '4. Blade Twist')):
            section = r[0][0]
            tables[section] = []
        elif section and re.match(r'^-?\d', r[0]):
            tables[section].append([float(c) for c in r[:5] if c != ''])
    return scal, log, {k: np.array(v) for k, v in tables.items()}


def c81(path):
    """A C81 table: the counts in the header, then CL, CD and CM, each a row of Mach numbers and a row per angle."""
    lines = open(path, errors='replace').read().replace('\r', '').split('\n')

    def fields(line, skip):
        out = []
        for k in range(skip, len(line), 7):
            s = line[k:k + 7].strip()
            if s:
                out.append(float(s))
        return out
    counts = lines[0][30:42]
    n = [int(counts[k:k + 2]) for k in range(0, 12, 2)]
    out, i = {}, 1
    for name, nm, na in (('cl', n[0], n[1]), ('cd', n[2], n[3]), ('cm', n[4], n[5])):
        mach = []
        while len(mach) < nm:
            mach += fields(lines[i], 7)
            i += 1
        alpha, val = [], []
        for _ in range(na):
            row = fields(lines[i], 0)
            i += 1
            while len(row) < nm + 1:
                row += fields(lines[i], 7)
                i += 1
            alpha.append(row[0])
            val.append(row[1:nm + 1])
        out[name] = (np.array(mach), np.array(alpha), np.array(val))
    return lines[0][:30].strip(), out


def fortran_tables(path):
    """DLR's n23012.f, read and not compiled: its DATA statements FCA, FCW and FCM, 41 angles from -20 to 20 deg for
    the Mach numbers 0.0 to 1.0 by 0.1, which the routine interpolates linearly (IMACH = INT(10 SMACH + 1)), in the
    form of a C81 table."""
    text = open(path, errors='replace').read().replace('\r', '')
    head = [ln[1:].strip() for ln in text.split('\n')[:13] if ln[:1] in ('C', 'c')]
    code = '\n'.join(ln[:72] for ln in text.split('\n') if ln[:1] not in ('C', 'c', '*', '!'))
    blocks = {}
    for m in re.finditer(r'DATA\s+(F(?:CA|CW|CM)\d+)\s*/(.*?)/', code, re.S):
        body = re.sub(r'\n     \S', ' ', m.group(2))
        blocks[m.group(1)] = floats(body)
    assert len(blocks) == 33 and all(len(v) == 41 for v in blocks.values())
    mach, alpha = np.round(np.arange(11) * 0.1, 10), np.arange(-20.0, 21.0)
    out = {name: (mach, alpha, np.array([blocks['F%s%d' % (key, k + 1)] for k in range(11)]).T)
           for name, key in (('cl', 'CA'), ('cd', 'CW'), ('cm', 'CM'))}
    return head[0] if head else '', out


def fit(table, mach, lo, hi):
    """At one Mach number, CL = a (alpha - alpha_0) and CD = d0 + d1 alpha + d2 alpha^2, alpha in radians, over lo to hi deg."""
    m, a, v = table['cl']
    cl = np.array([np.interp(mach, m, row) for row in v])
    md, ad, vd = table['cd']
    cd = np.array([np.interp(mach, md, row) for row in vd])
    s, sd = (a >= lo) & (a <= hi), (ad >= lo) & (ad <= hi)
    p = np.polyfit(np.radians(a[s]), cl[s], 1)
    q = np.polyfit(np.radians(ad[sd]), cd[sd], 2)
    return dict(mach=mach, range_deg=[lo, hi], rows=int(s.sum()), lift_slope=p[0], cl_at_zero=p[1],
                alpha_0_deg=-np.degrees(p[1] / p[0]), cl_miss=float(abs(cl[s] - np.polyval(p, np.radians(a[s]))).max()),
                drag_polar=[q[2], q[1], q[0]], cd_miss=float(abs(cd[sd] - np.polyval(q, np.radians(ad[sd]))).max()))


def mass_integrals(r, m, starts, end):
    """The blade's mass and its flap moment of inertia about the hub's centre, from each start to the tip, by three
    interpretations of a table: linear between stations, each station's value to the next (a step), and each station's value
    over the cell between the midpoints (the reading HART-I's file states)."""
    r, m = np.asarray(r), np.asarray(m)
    edges = np.concatenate([[r[0]], (r[1:] + r[:-1]) / 2.0, [r[-1]]])
    out = {}
    for a in starts:
        x = np.linspace(a, end, 400001)
        ys = {'linear': np.interp(x, r, m),
              'step': m[np.clip(np.searchsorted(r, x, side='right') - 1, 0, len(m) - 1)],
              'midpoints': m[np.clip(np.searchsorted(edges, x, side='right') - 1, 0, len(m) - 1)]}
        out[a] = {k: (float(np.trapz(y, x)), float(np.trapz(y * x * x, x))) for k, y in ys.items()}
    return out


def rectangle(c, t, rho, E, nu):
    """The section constants of the program's solid rectangle (the written beam, src/operation_elasticity.f90)."""
    G = E / (2.0 * (1.0 + nu))
    beta = (1.0 - 0.63 * (t / c) * (1.0 - t ** 4 / (12.0 * c ** 4))) / 3.0
    return dict(mass=rho * c * t, EA=E * c * t, EI_flap=E * c * t ** 3 / 12.0, EI_lag=E * t * c ** 3 / 12.0,
                GJ=G * beta * c * t ** 3, edgewise=rho * t * c ** 3 / 12.0, flapwise=rho * c * t ** 3 / 12.0,
                polar=rho * c * t * (c * c + t * t) / 12.0, x_cg=0.0, x_ta=0.0)


def main():
    d = sys.argv[1]
    prop = properties(os.path.join(d, 'properties'))
    h2 = structure_hart2(os.path.join(d, 'structprop-hart2'))
    h1 = structure_hart1(os.path.join(d, 'structprop-hart1'), prop['radius'])
    name, table = c81(os.path.join(d, 'NACA23012.C81'))
    R = prop['radius']
    ref = dict(sources=dict(dlr='https://www.dlr.de/en/site/hart-ii/workshop-data-overview/rotor-definition',
                            files=['properties', 'structprop-hart2', 'structprop-hart1', 'NACA23012.C81', 'n23012.f'] +
                                  (['hart2_blade_input_rel2.xls'] if len(sys.argv) > 2 else [])),
               program=PROGRAM, program_modes=PROGRAM_MODES, papers=PAPERS)

    print('[1] The rotor: DLR\'s file properties, beside the program\'s default')
    rows = [('blades', 'blades', 1), ('radius, m', 'radius', 'tip'), ('root cut-out, m', 'root_cutout', 'root'),
            ('blade bolt, m', 'blade_bolt', None), ('pitch bearing, m', 'pitch_bearing', None),
            ('pitch arm, m', 'pitch_arm', None), ('chord, m', 'chord', 'chord'), ('linear twist, deg/R', 'twist', 'twist'),
            ('radius of zero twist, m', 'zero_twist', None), ('precone, deg', 'precone', 'precone'),
            ('nominal speed, rad/s', 'speed', 'speed'), ('tab length, m', 'tab_length', None),
            ('tab thickness, m', 'tab_thickness', None), ('solidity', 'solidity', None), ('blade mass, kg', 'blade_mass', None),
            ('Lock number', 'lock_number', None)]
    for label, key, pkey in rows:
        pv = PROGRAM.get('blades') if pkey == 1 else PROGRAM.get(pkey) if pkey else None
        print('  %-26s DLR %-10s program %s' % (label, prop.get(key), '(none)' if pv is None else pv))
    print('  the program\'s zero of twist: pitch + twist (r/R - 0.75), so at %.3f m; DLR %.3f m'
          % (0.75 * PROGRAM['tip'], prop['zero_twist']))
    print('  sense of rotation: DLR "%s"; the program turns the hub at +speed about +z, gravity along -z, so'
          ' counter-clockwise viewed from above' % prop.get('sense'))
    print('  airfoil: DLR %s (C81 table "%s"); the program\'s blade element a lift slope and a drag polar' % (prop.get('airfoil'), name))
    ref['hart2'] = dict(properties=prop, structure=h2)

    if len(sys.argv) > 2:
        scal, log, t = afdd(sys.argv[2])
        print('\n[2] AFDD\'s spreadsheet (sheet bld_inp), against DLR\'s files')
        for line in log:
            print('  change: ' + line)
        for k, v in scal.items():
            print('  %-16s %s' % (k, v) + ('   (DLR %s)' % prop[k] if k in prop and abs(prop[k] - v) > 1e-12 else ''))
        st = np.array(h2['station'])
        checks = [('1', 1, 'x_cg'), ('1', 2, 'x_ta'), ('1', 3, 'x_ea'), ('2', 1, 'EA'), ('2', 2, 'EI_flap'),
                  ('2', 3, 'EI_lag'), ('2', 4, 'GJ'), ('3', 1, 'mass'), ('3', 2, 'edgewise'), ('3', 3, 'flapwise'), ('3', 4, 'polar')]
        for sec, col, key in checks:
            a = t[sec]
            same = a.shape[0] == len(st) and np.allclose(a[:, 0], st) and np.allclose(a[:, col], h2[key], rtol=1e-9, atol=1e-12)
            print('  table %s, %-9s %s' % (sec, key, 'the same at all %d stations' % len(st) if same else 'DIFFERS'))
        tw = t['4']
        model = 4.24 + 0 * tw[:, 0]
        out = tw[:, 0] > 0.44
        model[out] = -8.0 * (tw[out, 0] / R - 0.75)
        print('  table 4, twist: %d stations; 4.2 deg to 0.44 m, then -8 (r/R - 0.75) to within %.3f deg (DLR: 4.24 to 0.44 m)'
              % (len(tw), abs(tw[out, 1] - model[out]).max()))
        ref['hart2']['afdd'] = dict(scalars=scal, changes=log)

    print('\n[3] The section outboard of 0.44 m: HART-II against the program\'s solid rectangle, %.3f by %.3f m,'
          ' %g kg/m^3, %g Pa, nu %g' % (PROGRAM['chord'], PROGRAM['thickness'], PROGRAM['density'], PROGRAM['modulus'], PROGRAM['poisson']))
    rect = rectangle(PROGRAM['chord'], PROGRAM['thickness'], PROGRAM['density'], PROGRAM['modulus'], PROGRAM['poisson'])
    i = h2['station'].index(0.44)
    for key in ('mass', 'EA', 'EI_flap', 'EI_lag', 'GJ', 'edgewise', 'flapwise', 'polar', 'x_cg', 'x_ta', 'x_ea'):
        hv, pv = h2[key][i], rect.get(key, 0.0)
        print('  %-9s HART-II %-11.6g program %-11.6g %s' % (key, hv, pv, ('ratio %.3g' % (pv / hv)) if hv and pv else ''))
    ref['program_section'] = rect
    print('  the ratios a rectangle fixes: EI_lag/EI_flap = (c/t)^2, HART-II %.2f; EA/EI_flap = 12/t^2, HART-II t = %.4f m;'
          ' GJ/EI_flap <= (1/3)/(1+nu) * 4 ... an isotropic rectangle of HART-II\'s EI_flap, EI_lag and EA would need'
          % (h2['EI_lag'][i] / h2['EI_flap'][i], (12.0 * h2['EI_flap'][i] / h2['EA'][i]) ** 0.5))
    t_eq = (12.0 * h2['EI_flap'][i] / h2['EA'][i]) ** 0.5
    c_eq = t_eq * (h2['EI_lag'][i] / h2['EI_flap'][i]) ** 0.5
    E_eq = h2['EA'][i] / (c_eq * t_eq)
    beta = (1.0 - 0.63 * (t_eq / c_eq) * (1.0 - t_eq ** 4 / (12.0 * c_eq ** 4))) / 3.0
    G_eq = h2['GJ'][i] / (beta * c_eq * t_eq ** 3)
    print('  c %.4f m, t %.4f m, E %.4g Pa, and for its GJ, G %.4g Pa, so nu = E/(2G) - 1 = %.3f, beyond 0.5;'
          ' its density %.4g kg/m^3 gives a polar mass moment %.3g against %.3g'
          % (c_eq, t_eq, E_eq, G_eq, E_eq / (2.0 * G_eq) - 1.0, h2['mass'][i] / (c_eq * t_eq),
             h2['mass'][i] * (c_eq ** 2 + t_eq ** 2) / 12.0, h2['polar'][i]))

    print('\n[4] The blade\'s mass from DLR\'s table (DLR: %.2f kg) and its flap moment of inertia about the hub\'s centre' % prop['blade_mass'])
    mr = mass_integrals(h2['station'], h2['mass'], [0.0, 0.075, 0.15], R)
    for a, v in mr.items():
        print('  from %.3f m: ' % a + '; '.join('%s %.4f kg, I %.4f kg m^2' % (k, x[0], x[1]) for k, x in v.items()))
    I = mr[0.075]['linear'][1]
    fit48 = fit(table, PAPERS['test']['hover_tip_mach'] * 0.75, -4.0, 8.0)
    print('  the Lock number rho a c R^4 / I of the linear reading from the pitch bearing, I = %.4f kg m^2:' % I)
    for rho, a, why in ((1.225, 5.73, 'the program\'s air and lift slope'), (1.225, fit48['lift_slope'], 'the program\'s air, the fitted slope')):
        print('    rho %.3f, a %.3f (%s): %.2f' % (rho, a, why, rho * a * prop['chord'] * R ** 4 / I))
    Ip = rect['mass'] * (PROGRAM['tip'] ** 3 - PROGRAM['root'] ** 3) / 3.0
    print('  the program\'s blade: %.3f kg, I %.3f kg m^2, Lock number %.3f (rho 1.225, a 5.73)'
          % (rect['mass'] * (PROGRAM['tip'] - PROGRAM['root']), Ip, 1.225 * 5.73 * PROGRAM['chord'] * R ** 4 / Ip))
    print('  DLR\'s radii of gyration against the mass moments, outboard: m km_z^2 %.3g against the edgewise %.3g;'
          ' m km_e^2 %.3g against the flapwise %.3g' % (h2['mass'][i] * h2['km_z'][i] ** 2, h2['edgewise'][i],
                                                       h2['mass'][i] * h2['km_e'][i] ** 2, h2['flapwise'][i]))
    ref['hart2']['mass_integrals'] = {str(k): v for k, v in mr.items()}

    print('\n[5] The airfoil: DLR\'s NACA 23012 table fitted by the program\'s blade element, CL = a (alpha - alpha_0),'
          ' CD = d0 + d1 alpha + d2 alpha^2')
    fits = []
    for mach, lo, hi in ((0.0, -4.0, 8.0), (0.3, -4.0, 8.0), (fit48['mach'], -4.0, 8.0), (fit48['mach'], -2.0, 6.0), (0.5, -4.0, 8.0)):
        f = fit(table, mach, lo, hi)
        fits.append(f)
        print('  Mach %.4f, %+.0f to %+.0f deg (%d rows): a %.4f /rad, CL(0) %.4f, alpha_0 %.3f deg, CL miss %.4f;'
              ' d0 %.5f d1 %.5f d2 %.4f, CD miss %.5f' % (f['mach'], lo, hi, f['rows'], f['lift_slope'], f['cl_at_zero'],
                                                          f['alpha_0_deg'], f['cl_miss'], *f['drag_polar'], f['cd_miss']))
    label, ftab = fortran_tables(os.path.join(d, 'n23012.f'))
    ffits = [fit(ftab, mach, -4.0, 8.0) for mach in (0.0, fit48['mach'])]
    for f in ffits:
        print('  n23012.f ("%s"), Mach %.4f, -4 to +8 deg: a %.4f /rad, CL(0) %.4f, alpha_0 %.3f deg, CL miss %.4f;'
              ' d0 %.5f d1 %.5f d2 %.4f, CD miss %.5f' % (label, f['mach'], f['lift_slope'], f['cl_at_zero'], f['alpha_0_deg'],
                                                        f['cl_miss'], *f['drag_polar'], f['cd_miss']))
    f = ffits[1]
    print('  the two sources at Mach %.4f: slopes %.4f and %.4f (%.2f per cent), zero-lift angles %.3f and %.3f deg, d2 %.4f'
          ' and %.4f (%.1f per cent)' % (f['mach'], fit48['lift_slope'], f['lift_slope'],
                                         100.0 * abs(f['lift_slope'] / fit48['lift_slope'] - 1.0), fit48['alpha_0_deg'],
                                         f['alpha_0_deg'], fit48['drag_polar'][2], f['drag_polar'][2],
                                         100.0 * abs(f['drag_polar'][2] / fit48['drag_polar'][2] - 1.0)))
    print('  the preset\'s: Mach %.4f = 0.75 x the hover tip Mach number %.3f (Lim et al. 2003), -4 to +8 deg;'
          ' the program\'s lift has no alpha_0' % (fit48['mach'], PAPERS['test']['hover_tip_mach']))
    ref['hart2']['airfoil'] = dict(table=name, preset=fit48, fits=fits, fortran=dict(header=label, fits=ffits))

    print('\n[6] HART-I (DLR\'s structprop-hart1, stations in r/R of R = %.1f m; each value constant over the cell between'
          ' the midpoints, as the file states)' % R)
    j = len(h1['station']) - 1
    for key in ('mass', 'EI_flap', 'EI_lag', 'GJ', 'itheta'):
        print('  outboard %-8s HART-I %-10.6g HART-II %s' % (key, h1[key][j], h2['polar' if key == 'itheta' else key][i]))
    print('  outboard chord %.4f m, CG %.4f m aft of the elastic axis, pitch axis %.4f m aft of it; twist %.3f to %.3f deg'
          % (h1['chord_over_R'][j] * R, h1['xi_over_R'][j] * R, h1['e0_over_R'][j] * R, h1['twist'][0], h1['twist'][j]))
    mr1 = mass_integrals(h1['station'], h1['mass'], [0.0, 0.075, 0.15], R)
    print('  its blade from 0, 0.075 and 0.15 m by the midpoints: ' + ', '.join('%.4f kg' % mr1[a]['midpoints'][0] for a in mr1))
    print('  KP2 = (kp/R)^2 outboard %.3g, so m kp^2 = %.3g kg m, against ITHETA %.3g kg m: a factor %.1f'
          % (h1['kp2'][j], h1['mass'][j] * h1['kp2'][j] * R * R, h1['itheta'][j], h1['itheta'][j] / (h1['mass'][j] * h1['kp2'][j] * R * R)))
    ref['hart1'] = dict(structure=h1, mass_integrals={str(k): v for k, v in mr1.items()})

    print('\n[7] The frequencies at the nominal speed, per revolution')
    for key in ('dlr_finite_elements', 'camrad_ii'):
        print('  %s: %s' % (key, ', '.join('%s %.3f' % kv for kv in PAPERS[key]['modes'].items())))
    s = PAPERS['shake_test_torsion']
    print('  torsion of the four blades, shake test: %s without rotation, %s with it' % (s['nonrotating'], s['rotating']))
    print('  the program\'s uniform blade of 2 cm, 109.12 rad/s: ' + ', '.join('%s %.4f' % kv for kv in PROGRAM_MODES.items()))
    dlr = PAPERS['dlr_finite_elements']['modes']
    print('  the program over DLR: ' + ', '.join('%s %.2f' % (k, PROGRAM_MODES[k] / dlr[k]) for k in dlr))

    with open(os.path.join(HERE, 'hart_reference.json'), 'w') as f:
        json.dump(ref, f, indent=1, default=float)
        f.write('\n')


if __name__ == '__main__':
    main()

"""The spacecraft's burn timing from the program's records, for the gallery's figures: the flights with and without the
burn found, the design iterations of the two runs, the sweep of starts, the reference, and the derivative checks.
Every number the figures draw is a record of the program or of the reference script, or a stated reduction of one;
the checks below run before anything is written and print what they compare.

    python3 -I sat_extract.py <tests/sat> <sat_post.json>"""
import json, math, os, re, sys
import numpy as np

SAT, OUT = sys.argv[1], sys.argv[2]
FLOAT = re.compile(r'[-+]?\d+\.\d*(?:[EeDd]?[-+]\d+)?')


def records(path):
    out = {}
    for line in open(path):
        r = json.loads(line)
        out.setdefault(r['record'], []).append(r)
    return out


def number(s):
    """A Fortran number, also one whose exponent lost its E (2.2251-308)."""
    s = s.replace('D', 'E').replace('d', 'E')
    if 'E' not in s.upper():
        s = re.sub(r'(\d)([-+]\d+)$', r'\1E\2', s)
    return float(s)


def rotation(e):
    """The rotation of the Euler parameters e0..e3, from the body's axes to the axes of the Earth's centre."""
    e0, e1, e2, e3 = e
    return np.array([[1 - 2 * (e2 * e2 + e3 * e3), 2 * (e1 * e2 - e0 * e3), 2 * (e1 * e3 + e0 * e2)],
                     [2 * (e1 * e2 + e0 * e3), 1 - 2 * (e1 * e1 + e3 * e3), 2 * (e2 * e3 - e0 * e1)],
                     [2 * (e1 * e3 - e0 * e2), 2 * (e2 * e3 + e0 * e1), 1 - 2 * (e1 * e1 + e2 * e2)]])


def design_log(path, duration, limit):
    """The burn's design iterates: J (the impulse over the scale), the work from the energy law's residual, the design
    (thrust, start and length over the limit and the duration), the stationarity and the energy law's multiplier. The
    trim's iterates, whose residual has fewer than seven entries, come first and are skipped."""
    out, cur = [], None
    for line in open(path):
        if line.startswith('design iterate '):
            f = line.split()
            c = [number(x) for x in f[8:]]
            cur = dict(k=int(f[2]), J=number(f[5]), c=c) if len(c) >= 7 else None
        elif line.startswith('design iteration ') and cur is not None:
            head, rest = line.split('|dJ/ds + A^T mu| =')
            kkt, rest = rest.split('shift =')
            shift, rest = rest.split('s =', 1)
            s, mu = rest.split('mu =')
            s = [number(x) for x in s.split()]
            mu = [number(x) for x in mu.split()]
            cur.update(kkt=number(kkt.strip()), shift=number(shift.strip()), thrust=s[0] * limit,
                       start=s[1] * duration, length=s[2] * duration, mu_energy=mu[0], mu_thrust=mu[2])
            out.append(cur)
            cur = None
    return out


def flight(rec):
    inst = rec['instant']
    g = {k: np.array([r[k] for r in inst]) for k in ('t', 'altitude', 'speed', 'energy', 'power', 'supplied')}
    g['place'] = np.array([r['place'] for r in inst])
    g['velocity'] = np.array([r['velocity'] for r in inst])
    g['euler'] = np.array([r['euler'] for r in inst])
    g['wheels'] = np.array([r['wheel_speeds'] for r in inst])
    return g


def attitude(g):
    """The body's x axis in the Earth's axes, the angle between it and the velocity, and the pitch of the body about
    the orbit's normal from the local horizontal (x along the horizontal velocity, z toward the Earth)."""
    xb = np.array([rotation(e)[:, 0] for e in g['euler']])
    zb = np.array([rotation(e)[:, 2] for e in g['euler']])
    v, r = g['velocity'], g['place']
    vhat = v / np.linalg.norm(v, axis=1)[:, None]
    misalign = np.degrees(np.arccos(np.clip(np.sum(xb * vhat, axis=1), -1, 1)))
    z_lv = -r / np.linalg.norm(r, axis=1)[:, None]
    n = np.cross(r, v); n /= np.linalg.norm(n, axis=1)[:, None]
    y_lv = -n
    x_lv = np.cross(y_lv, z_lv)
    # pitch: the angle of the body's x axis above the local horizontal, positive away from the Earth
    pitch = np.degrees(np.arctan2(-np.sum(xb * z_lv, axis=1), np.sum(xb * x_lv, axis=1)))
    gamma = np.degrees(np.arcsin(np.clip(np.sum(vhat * (-z_lv), axis=1), -1, 1)))   # flight-path angle
    return xb, misalign, pitch, gamma


def thrust_of(t, burn):
    F, t0, L = burn
    ph = (np.maximum(0.0, t - t0) - np.maximum(0.0, t - t0 - L)) / L
    return F * np.sin(math.pi * ph) ** 2


def main():
    lim = records(os.path.join(SAT, 'design_from_limit', 'satellite_dynamics.jsonl'))
    off = records(os.path.join(SAT, 'flight_burn_off_settled', 'satellite_dynamics.jsonl'))
    uns = records(os.path.join(SAT, 'flight_burn_off_unsettled', 'satellite_dynamics.jsonl'))
    four = records(os.path.join(SAT, 'design_from_4mN', 'satellite_dynamics.jsonl'))
    setup, burn, planet = lim['setup'][0], lim['burn'][0], lim['planet'][0]
    T, limit = setup['duration'], setup['thrust_limit']
    fl, fo, fu = flight(lim), flight(off), flight(uns)
    print('checks')
    # (a) the energy: the per-instant supplied of the program, not trapezoids of the power
    print(f'  supplied at the end: with the burn {fl["supplied"][-1]:.6e} J, without {fo["supplied"][-1]:.4f} J')
    # (b) the impulse: F L / 2 of the burn found against the program's quadrature
    F, t0, L = burn['burn']
    print(f'  impulse: F L/2 = {F * L / 2:.7f} N s, record {burn["impulse"]:.7f} N s')
    # (c) the Euler parameters: the thrust's work along the body's x axis against the air's work
    xb, mis, pitch, gamma = attitude(fl)
    tt = np.linspace(t0, t0 + L, 40001)
    v_i = np.array([np.interp(tt, fl['t'], fl['velocity'][:, k]) for k in range(3)]).T
    x_i = np.array([np.interp(tt, fl['t'], xb[:, k]) for k in range(3)]).T
    x_i /= np.linalg.norm(x_i, axis=1)[:, None]
    p_thrust = thrust_of(tt, burn['burn']) * np.sum(x_i * v_i, axis=1)
    w_thrust = float(np.sum(0.5 * (p_thrust[1:] + p_thrust[:-1]) * np.diff(tt)))
    xb_t = np.array([rotation(e).T[:, 0] for e in fl['euler']])                    # the transposed reading
    x_t = np.array([np.interp(tt, fl['t'], xb_t[:, k]) for k in range(3)]).T
    x_t /= np.linalg.norm(x_t, axis=1)[:, None]
    w_trans = float(np.sum(0.5 * (thrust_of(tt, burn['burn'])[1:] * np.sum(x_t * v_i, axis=1)[1:]
                                  + thrust_of(tt, burn['burn'])[:-1] * np.sum(x_t * v_i, axis=1)[:-1]) * np.diff(tt)))
    print(f'  thrust work along body x: {w_thrust:.3f} J (transposed rotation: {w_trans:.3f} J); '
          f'the air removes {-fo["supplied"][-1]:.3f} J without the burn; the reference\'s burn work '
          f'{json.load(open(os.path.join(SAT, "reference", "ref_study_attitude.json")))["work_burn"]:.3f} J')
    print(f'  angle of body x to the velocity: largest {mis.max():.3f} deg over the orbit, '
          f'{mis[(fl["t"] >= t0) & (fl["t"] <= t0 + L)].max():.3f} deg over the arc')
    # (d) the times, from the records at their spacing
    k_v, k_h = int(fl['speed'].argmax()), int(fl['altitude'].argmin())
    def vertex(y, k):                                   # the parabola through three records about a sample
        t3, y3 = fl['t'][k - 1:k + 2], y[k - 1:k + 2]
        a, b, _ = np.polyfit(t3 - t3[1], y3, 2)
        return float(t3[1] - b / (2 * a))
    t_vpeak, t_hmin = vertex(fl['speed'], k_v), vertex(fl['altitude'], k_h)
    print(f'  parabolas through the records: speed peak {t_vpeak:.2f} s, least altitude {t_hmin:.2f} s')
    print(f'  speed peak at {fl["t"][k_v]:.1f} s, least altitude at {fl["t"][k_h]:.1f} s; the burn\'s middle '
          f'{burn["middle"]:.3f} s; half the period {T / 2:.3f} s')
    xu, misu, pitchu, gammau = attitude(fu)
    xo, miso, pitcho, gammao = attitude(fo)
    k_ho = int(fo['altitude'].argmin())
    print(f'  pitch at the least altitude: settled {pitcho[k_ho]:.3f} deg, unsettled {pitchu[k_ho]:.3f} deg')
    # the design iterations of the two runs
    runs = {}
    for name, rec_ in (('design_from_limit', lim), ('design_from_4mN', four)):
        its = design_log(os.path.join(SAT, name, 'run_design_lines.log'), T, limit)
        b_ = rec_['burn'][0]                                # each run's own scales, from its burn stated
        runs[name] = dict(k=[i['k'] for i in its], impulse=[b_['impulse_scale'] * i['J'] for i in its],
                          work=[-i['c'][0] * b_['energy_scale'] for i in its], kkt=[i['kkt'] for i in its],
                          thrust_mN=[1e3 * i['thrust'] for i in its], start=[i['start'] for i in its],
                          length=[i['length'] for i in its], middle=[i['start'] + i['length'] / 2 for i in its],
                          mu_energy=[i['mu_energy'] for i in its])
        print(f'  {name}: {len(its)} iterates, last: impulse {runs[name]["impulse"][-1]:.7f} N s, thrust '
              f'{runs[name]["thrust_mN"][-1]:.4f} mN, middle {runs[name]["middle"][-1]:.3f} s, length '
              f'{runs[name]["length"][-1]:.3f} s, kkt {runs[name]["kkt"][-1]:.3e}')
    b4 = four['burn'][0]
    # the sweep of starts and the reference
    sweep = [tuple(float(x) for x in line.split()) for line in open(os.path.join(SAT, 'sweep', 'sweep.txt'))
             if line.strip() and 'failed' not in line]
    ref = json.load(open(os.path.join(SAT, 'reference', 'ref_study_attitude.json')))
    # the derivative checks
    checks = {}
    for name in ('derivative_check_generic_ends', 'derivative_check_end_on_stage'):
        base = os.path.join(SAT, name)
        sens = records(os.path.join(base, 'sens', 'satellite_dynamics.jsonl'))['sensitivity'][0]
        b0 = sens['burn']
        rows = []
        for j, key in enumerate(('A', 's', 'l')):
            fds = []
            for tp, tm in (('+', '-'), ('++', '--')):
                plus = records(os.path.join(base, f'fd_{key}{tp}', 'satellite_dynamics.jsonl'))
                minus = records(os.path.join(base, f'fd_{key}{tm}', 'satellite_dynamics.jsonl'))
                hp = plus['setup'][0]['burn'][0][j] - b0[j]
                hm = minus['setup'][0]['burn'][0][j] - b0[j]
                assert abs(hp + hm) < 1e-12 * max(1.0, abs(hp)), (name, key, hp, hm)
                d = (plus['balance'][0]['supplied'] - minus['balance'][0]['supplied']) / (2 * hp)
                fds.append(dict(h=hp, d=d))
            rows.append(dict(coordinate=['thrust', 'start', 'length'][j], expansion=sens['work_expansion'][j],
                             reverse=sens['work_reverse'][j], fd=sorted(fds, key=lambda q: q['h'])))
        checks[name] = dict(burn=b0, work=sens['work'], rows=rows)
        for r in rows:
            rel = lambda x: abs(x - r['reverse']) / abs(r['reverse'])
            print(f'  {name} {r["coordinate"]}: expansion {rel(r["expansion"]):.1e}, central differences ' +
                  ', '.join(f'h {q["h"]:.0e}: {rel(q["d"]):.1e}' for q in r['fd']))
    t_dense = np.linspace(0.0, T, 6001)
    v_d = np.array([np.interp(t_dense, fl['t'], fl['velocity'][:, k]) for k in range(3)]).T
    x_d = np.array([np.interp(t_dense, fl['t'], xb[:, k]) for k in range(3)]).T
    x_d /= np.linalg.norm(x_d, axis=1)[:, None]
    p_dense = thrust_of(t_dense, burn['burn']) * np.sum(x_d * v_d, axis=1)
    # the air's work in the flight with the burn: its recorded power less the thrust's, by trapezoids, against the
    # same trapezoids of the flight without the burn, whose record is the program's own quadrature
    p_thr = thrust_of(fl['t'], burn['burn']) * np.sum(xb * fl['velocity'], axis=1)
    trap = lambda y: float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(fl['t'])))
    air_off_trap, air_on_trap = trap(fo['power']), trap(fl['power'] - p_thr)
    air_on = float(fo['supplied'][-1]) + (air_on_trap - air_off_trap)
    print(f'  the air: without the burn {fo["supplied"][-1]:.4f} J (trapezoids {air_off_trap:.4f} J); with the burn '
          f'{air_on:.4f} J, so the program\'s thrust does {fl["supplied"][-1] - air_on:.4f} J, against {w_thrust:.4f} J '
          f'by the quadrature of the records')
    result = dict(
        setup=dict(duration=T, steps=setup['steps'], thrust_limit=limit, perigee_km=setup['altitude'],
                   eccentricity=setup['eccentricity'], inclination=setup['inclination'], scheme='DIRK',
                   order=setup['order'], mass=lim['spacecraft'][0]['mass'], radius=planet['equatorial_radius']),
        burn=dict(thrust=F, start=t0, length=L, middle=burn['middle'], impulse=burn['impulse'],
                  impulse_FL2=F * L / 2, mu_energy=burn['mu_energy'], mu_bounds=burn['mu_bounds'],
                  thrust_work=w_thrust, speed_peak=float(fl['t'][k_v]), lowest=float(fl['t'][k_h]),
                  speed_peak_fit=t_vpeak, lowest_fit=t_hmin, misalign_arc=float(mis[(fl['t'] >= t0) & (fl['t'] <= t0 + L)].max()),
                  energy_scale=burn['energy_scale'], impulse_scale=burn['impulse_scale'],
                  air_with_burn=air_on, thrust_work_program=float(fl['supplied'][-1]) - air_on),
        burn_4mN=dict(thrust=b4['burn'][0], start=b4['burn'][1], length=b4['burn'][2], impulse=b4['impulse'],
                      middle=b4['middle'], ended=b4['ended']),
        flight=dict(t=fl['t'].tolist(), altitude_km=(fl['altitude'] / 1e3).tolist(), speed=fl['speed'].tolist(),
                    supplied=fl['supplied'].tolist(), power=fl['power'].tolist(),
                    misalign=mis.tolist(), pitch=pitch.tolist(), gamma=gamma.tolist(),
                    wheels_rpm=(fl['wheels'] * 60 / (2 * math.pi)).tolist() if np.abs(fl['wheels']).max() < 1e3
                    else fl['wheels'].tolist(),
                    plane=None),
        off=dict(t=fo['t'].tolist(), supplied=fo['supplied'].tolist(), power=fo['power'].tolist(),
                 pitch=pitcho.tolist(), altitude_km=(fo['altitude'] / 1e3).tolist(), speed=fo['speed'].tolist()),
        unsettled=dict(t=fu['t'].tolist(), pitch=pitchu.tolist()),
        thrust_dense=dict(t=t_dense.tolist(), mN=(1e3 * thrust_of(t_dense, burn['burn'])).tolist(),
                          power=p_dense.tolist()),
        unsettled_reference=json.load(open(os.path.join(SAT, 'reference', 'ref_attitude.json'))),
        reference_mu_thrust=ref['mu_thrust'],
        runs=runs,
        sweep=dict(start=[s[0] for s in sweep], supplied=[s[1] for s in sweep], work=[s[2] for s in sweep]),
        reference={k: ref[k] for k in ('start', 'length', 'middle', 'impulse', 'mu_energy', 't_perigee', 't_fastest',
                                       'work_burn', 'work_air', 'v_eff', 'v_circ', 'cda', 'thrust', 'I_s',
                                       'mu_thrust', 'stationarity')}
                  | dict(slsqp={k: v for k, v in ref['slsqp'].items()}, newton=True)
                  | dict(sweep_starts=list(ref['sweep_starts']), sweep_works=list(ref['sweep_works'])),
        checks=checks)
    # the orbit in its own plane: the perifocal axes from the place and velocity at the least altitude
    r, v = fl['place'], fl['velocity']
    n = np.cross(r[k_h], v[k_h]); n /= np.linalg.norm(n)
    p = r[k_h] / np.linalg.norm(r[k_h]); q = np.cross(n, p)
    result['flight']['plane'] = dict(x=(r @ p / 1e3).tolist(), y=(r @ q / 1e3).tolist())
    json.dump(result, open(OUT, 'w'))
    print('written', OUT)


if __name__ == '__main__':
    main()

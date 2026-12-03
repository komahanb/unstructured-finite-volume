"""HART-II's baseline case (BL): the program's trimmed run beside the published measurements and computations.

    python3 -I -B hart_baseline_comparison.py RUN_DIR SERIES_JSON [C81_TABLE [BLADE_MOTION_DIR]]

RUN_DIR is a run of the trimmed controls whose record has every instant (at most 720 steps), and SERIES_JSON the
file hart_forward_flight_check.py writes from it with its second argument. Over the last revolution the script
states, for each beam and their mean, the tip's elastic flap w (up), its lag back -v and its elastic torsion phi
(nose up), HART-II's sign conventions (Sa et al. 2012: "positive when the blade undergoes flap-up, lag-back, and
nose-up motions"; the flap with the precone removed, the torsion with the control and the pretwist removed), and at
r/R = 0.87 the normal force M^2 c_n = N' / ((1/2) rho a^2 c), N' = L' cos alpha + D' sin alpha, and the moment about
the quarter chord M^2 c_m = (U / a)^2 C_m. The blade's azimuth is psi, 0 aft over the sting, HART-II's.

The sources quoted here do not say whether DLR's control angles, measured at the blade's root, include the control
system's compliance, the model's spring at the pitch bearing. The script therefore states both references: the
setting's controls and the tip's twist phi as they are, and the controls with the bearing's twist phi_b added (its
mean to the collective, its first harmonic to the cyclic) with the tip's twist taken relative to the bearing,
phi - phi_b.

With C81_TABLE, DLR's NACA23012.C81 of the rotor definition data (read by hart_reference.py's c81), the script also
states M^2 c_m at r/R = 0.87 with the table's C_m at the run's own angle of attack and Mach number, linear between the
table's entries, the run itself unchanged: for a run of the constant C_m, what the table would give in its place, to
the first order; for a run of the table (moment_coefficient = table), a check of the run's own C_m, which the series
gives in its fifth column.

With BLADE_MOTION_DIR, the directory Blade_Motion_Measured of DLR's blade motion data (blade_motion_data.zip of the
HART-II workshop's data), the script also states the tip's torsion, from the hub and relative to the bearing, its
flap and its lag against DLR's files, tors_tip.BL, flap_tip.BL and lag_tip.BL (the flap in 100 z/R and the lag in
100 y/R, R = 2000 mm, the lag positive back, as lag.BL states, "Lag positive"): first against the four blades' mean,
the counterpart of the beams' mean, since the program's four blades are alike, and then against each blade at its
own azimuths; for each, the beams' mean less the measurement, its mean and its root mean square about that mean.
Kumar et al.'s figures are blade 1's: TIP_TORSION is within 0.026 deg of its file and TIP_FLAP_MM within 0.43 mm
(root mean square), whereas Biedron and Lee-Rausch's line, TIP_TORSION_BIEDRON, is the four blades' mean, within
0.016 deg. Kumar et al.'s Fig. 12 plots the lag with the opposite sign, lead positive: blade 1's file is +37.4 mm on
average, lagged back, and the figure's points about -37 mm. DLR's trim file of the case (rotor_trim_data.zip,
BL-trim) states "Theta_75 3.8deg collective control at r/R=0.75", whereas Biedron and Lee-Rausch's Table 1 states
the same controls "measured relative to r/R = 0.70"; the script states both radii.

The published values below come from three sources. The trim is quoted from the text. The tip deformation and the
airloads at 87 per cent are read by eye from the figures, at the azimuths given, and are approximate (about 0.1 deg,
2 mm and 0.003 in M^2 c_n); BLADE_MOTION_DIR scores the tip's deformation against DLR's files themselves.
  Biedron and Lee-Rausch, AIAA 2008-7341 (the controls at r/R = 0.70; psi = 0 aft; 3300 N, "nominally zero rolling
    and pitching moments (on the order of 20 - 30 N m)"): Table 1, measured; Table 2, FUN3D/CAMRAD II; OVERFLOW-2/
    CAMRAD II (their Ref. 23).
  Sa, You, Park, Park and Jung, Int'l J. of Aeronautical & Space Sci. 13(3), 349-360 (2012): trim targets 3300 N,
    20 N m and -20 N m (rolling positive advancing side down, pitching positive nose up); KFLOW/CAMRAD II controls
    2.51, 1.39, -1.16 deg (the radius not stated in the text); Fig. 4(a), measured M^2 c_n at 87 per cent; Fig. 4(b),
    measured M^2 c_m; Fig. 5(a), its part of 1 to 10 per revolution.
  Arun Kumar, Viswamurthy and Ganguli, "Correlation of helicopter rotor aeroelastic response with HART-II wind tunnel
    test data" (2008): Figs. 11, 12 and 13, the measured tip flap, lag and elastic torsion, and in Figs. 11 and 13 the
    predictions of UMARC/I (theirs, with a free wake, trimmed to the measured collective and zero first harmonic
    flapping) and of the workshop's Teams A (CAMRAD II), B (DLR's S4) and C (HOST with METAR, MESIR, MENTHE and
    ARHIS), their Table 5; read at every 22.5 degrees of azimuth, UMARC/I's smooth curve at every 45 degrees on the
    torsion.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

run, series_path = Path(sys.argv[1]), Path(sys.argv[2])
records = [json.loads(line) for line in open(run / 'rotorcraft_dynamics.jsonl')]
setup = next(r for r in records if r['record'] == 'setup')
num = lambda k: float(setup[k][0] if isinstance(setup[k], list) else setup[k])
data = json.loads(series_path.read_text())
steps = int(data['steps'])
sound, chord, density = float(data['sound_speed']), float(data['chord']), float(data['air_density'])
moment_coefficient = float(data['pitching_moment'])
tabulated = data.get('moment_coefficient') == 'table'

# theta_0, theta_1c, theta_1s in degrees, theta_0 at r/R = 0.70 as Biedron and Lee-Rausch's tables state it, whereas
# DLR's trim file (BL-trim) puts the measured 3.80 at r/R = 0.75
CONTROLS = {
    'measured (Biedron and Lee-Rausch, Table 1)': (3.80, 1.92, -1.34),
    'FUN3D/CAMRAD II (Table 2)': (3.47, 1.77, -0.97),
    'OVERFLOW-2/CAMRAD II (their Ref. 23)': (3.31, 1.53, -0.95),
}
# read from the figures, approximate: (azimuth in degrees, value); TIP_TORSION and TIP_FLAP_MM, from Kumar et al.'s
# Figs. 13 and 11, are blade 1's, within 0.025 deg and 0.40 mm of its files (tors_tip.BL, flap_tip.BL)
TIP_TORSION = [(0, -1.0), (20, -1.0), (35, -0.85), (50, -0.85), (65, -0.75), (80, -0.35), (95, 0.2), (110, 0.0),
               (125, -0.4), (140, -0.75), (155, -1.35), (170, -1.6), (185, -1.5), (200, -1.3), (215, -0.8),
               (230, -0.35), (245, -0.05), (260, 0.1), (275, 0.4), (290, 0.2), (305, -0.15), (320, -0.55),
               (335, -0.85), (350, -0.9)]
# Biedron and Lee-Rausch (2008), Fig. 21(a): DLR's measured tip torsion of the baseline as they plot it, its line
# without the error bars of the blades' spread, digitized from the figure's pixels every 15 degrees (about 0.05 deg):
# the four blades' mean, within 0.016 deg of the mean of their files
TIP_TORSION_BIEDRON = [(0, -1.29), (15, -1.41), (30, -1.21), (45, -1.12), (60, -1.07), (75, -0.9), (90, -0.62),
                       (105, -0.53), (120, -0.84), (135, -1.08), (150, -1.41), (165, -1.83), (180, -1.77),
                       (195, -1.56), (210, -1.26), (225, -0.92), (240, -0.64), (255, -0.44), (270, -0.18),
                       (285, -0.23), (300, -0.43), (315, -0.68), (330, -0.9), (345, -1.17)]
TIP_FLAP_MM = [(3, -12), (18, -15), (33, -17), (48, -19), (63, -23), (78, -27), (93, -29), (108, -29), (123, -27),
               (138, -24), (153, -20), (168, -17), (183, -14), (198, -12), (213, -9), (228, -5), (243, -1), (258, 3),
               (273, 8), (288, 8), (303, 5), (318, 0), (333, -5), (348, -9)]
CODES_TIP_TORSION = {
    'UMARC/I': [(0, -0.35), (45, -0.12), (90, -0.30), (135, -0.75), (180, -1.20), (225, -1.10), (270, -0.75),
                (315, -0.45)],
    'Team A, CAMRAD II': [(0, -0.50), (22.5, -0.40), (45, -0.65), (67.5, -1.00), (90, -0.80), (112.5, -0.50),
                          (135, -0.70), (157.5, -1.05), (180, -1.25), (202.5, -1.05), (225, -0.60), (247.5, -0.50),
                          (270, -0.55), (292.5, -0.65), (315, -0.80), (337.5, -0.90)],
    'Team B, S4': [(0, -2.00), (22.5, -2.20), (45, -2.30), (67.5, -2.33), (90, -2.45), (112.5, -2.75), (135, -2.78),
                   (157.5, -2.70), (180, -2.85), (202.5, -2.65), (225, -2.12), (247.5, -1.97), (270, -1.93),
                   (292.5, -1.93), (315, -1.87), (337.5, -1.83)],
    'Team C, HOST': [(0, -1.00), (22.5, -0.97), (45, -1.00), (67.5, -1.02), (90, -1.00), (112.5, -1.02), (135, -1.25),
                     (157.5, -1.50), (180, -1.62), (202.5, -1.50), (225, -1.30), (247.5, -0.85), (270, -0.65),
                     (292.5, -0.68), (315, -0.80), (337.5, -0.90)],
}
CODES_TIP_FLAP_MM = {
    'UMARC/I': [(0, -11), (22.5, -13), (45, -16), (67.5, -22), (90, -28), (112.5, -28), (135, -19), (157.5, -12),
                (180, -7), (202.5, -5), (225, -1), (247.5, 5), (270, 12), (292.5, 14), (315, 8), (337.5, -1)],
    'Team A, CAMRAD II': [(0, -16), (22.5, -14), (45, -16), (67.5, -22), (90, -24), (112.5, -24), (135, -22),
                          (157.5, -17), (180, -11), (202.5, -12), (225, -9), (247.5, -5), (270, 2), (292.5, 4),
                          (315, -1), (337.5, -9)],
    'Team B, S4': [(0, -22), (22.5, -21), (45, -22), (67.5, -26), (90, -31), (112.5, -28), (135, -26), (157.5, -22),
                   (180, -16), (202.5, -13), (225, -10), (247.5, -6), (270, -3), (292.5, -8), (315, -13), (337.5, -18)],
    'Team C, HOST': [(0, -16), (22.5, -14), (45, -17), (67.5, -21), (90, -24), (112.5, -23), (135, -22), (157.5, -24),
                     (180, -18), (202.5, -13), (225, -10), (247.5, -6), (270, -2), (292.5, -1), (315, -5), (337.5, -9)],
}
# lag back, from Kumar et al.'s Fig. 12, whose points are about -37 mm: the figure plots lead positive, the negative
# of DLR's lag_tip.BL (lag positive)
TIP_LAG_MM_MEAN = 37
NORMAL_87 = [(0, 0.093), (75, 0.100), (90, 0.100), (110, 0.098), (130, 0.085), (160, 0.058), (180, 0.062),
             (210, 0.080), (240, 0.110), (255, 0.120), (270, 0.112), (340, 0.110)]
NORMAL_87_MEAN = 0.090
LOW_PASS_87 = [(0, 0.003), (15, -0.013), (30, -0.011), (50, -0.017), (80, 0.010), (105, 0.009), (130, -0.010),
               (160, -0.034), (210, -0.003), (250, 0.029), (280, 0.012), (300, -0.002), (345, 0.019)]
MOMENT_87_MEAN = -0.0026


def harmonics(psi, value, highest):
    """Mean and the amplitude and phase of each harmonic, value = c0 + sum a_n cos(n psi - phase_n), by least squares."""
    columns = [np.ones_like(psi)]
    for n in range(1, highest + 1):
        columns += [np.cos(n * psi), np.sin(n * psi)]
    coefficients = np.linalg.lstsq(np.column_stack(columns), value, rcond=None)[0]
    out = [coefficients[0]]
    for n in range(1, highest + 1):
        c, s = coefficients[2 * n - 1], coefficients[2 * n]
        out.append((math.hypot(c, s), math.degrees(math.atan2(s, c)) % 360))
    return out


def low_pass(psi, value, lowest, highest):
    """The part of 1 to 10 per revolution of a periodic series, by its harmonics."""
    order = np.argsort(psi)
    p, v = psi[order], value[order]
    columns = [np.ones_like(p)] + [f(n * p) for n in range(1, highest + 1) for f in (np.cos, np.sin)]
    coefficients = np.linalg.lstsq(np.column_stack(columns), v, rcond=None)[0]
    part = np.zeros_like(p)
    for n in range(lowest, highest + 1):
        part += coefficients[2 * n - 1] * np.cos(n * p) + coefficients[2 * n] * np.sin(n * p)
    return p, part


def extremes(psi, value):
    i, j = int(np.argmin(value)), int(np.argmax(value))
    return value[i], math.degrees(psi[i]) % 360, value[j], math.degrees(psi[j]) % 360


print(f'run {run.name}: theta_75 {num("pitch"):.4f} deg (DLR\'s trim file: 3.80 at r/R = 0.75), so theta_70 '
      f'{num("pitch") - 0.05 * num("twist"):.4f} deg '
      f'(twist {num("twist"):g} deg/R); theta_1c {num("cyclic_cosine"):.4f}, theta_1s {num("cyclic_sine"):.4f} deg; '
      f'elastic twist {"yes" if data["twisted"] else "no"}')
for name, (t0, tc, ts) in CONTROLS.items():
    print(f'   {name:45s} theta_0 {t0:5.2f}, theta_1c {tc:5.2f}, theta_1s {ts:5.2f}')
watched = {r['name']: np.array(r['values'], dtype=float) for r in records if r['record'] == 'monitor'}
if 'airframe force z' in watched:
    last = slice(-steps, None)
    print(f'last revolution: thrust {-watched["airframe force z"][last].mean():.2f} N, airframe moment x '
          f'{watched["airframe moment x"][last].mean():+.2f}, y {watched["airframe moment y"][last].mean():+.2f} N m, '
          f'shaft torque {watched["shaft torque"][last].mean():.2f} N m')

tip, flap, lag, normal, moment, bearing = {}, {}, {}, {}, {}, {}
all_psi = []
for blade, samples in data['blades'].items():
    psi = np.array(samples['psi'][-steps:]) % (2 * math.pi)
    station = np.array(samples['station'][-steps:])
    alpha, u2, lift, drag = station.T[:4]
    # the run's own C_m at the station, a fifth column since the table; the constant before it
    section_moment = station.T[4] if station.shape[1] > 4 else np.full_like(u2, moment_coefficient)
    all_psi.append(psi)
    tip[blade] = np.degrees(np.array(samples['tip_phi'][-steps:]))
    if samples.get('bearing_phi'):
        bearing[blade] = np.degrees(np.array(samples['bearing_phi'][-steps:]))
    flap[blade] = 1000 * np.array(samples['tip_w'][-steps:])
    lag[blade] = -1000 * np.array(samples['tip_v'][-steps:])
    normal[blade] = (lift * np.cos(alpha) + drag * np.sin(alpha)) / (0.5 * density * sound**2 * chord)
    moment[blade] = u2 / sound**2 * section_moment
blades = list(data['blades'])
psi_all = np.concatenate(all_psi)
if bearing:
    hb = harmonics(psi_all, np.concatenate([bearing[b] for b in blades]), 2)
    (a1, p1) = hb[1]
    b1c, b1s = a1 * math.cos(math.radians(p1)), a1 * math.sin(math.radians(p1))
    print(f'the twist at the bearing over the last revolution, the beams together: mean {hb[0]:+.4f} deg, first harmonic '
          f'{b1c:+.4f} cos psi {b1s:+.4f} sin psi, second {hb[2][0]:.4f} deg; the controls with it: theta_70 '
          f'{num("pitch") - 0.05 * num("twist") + hb[0]:.4f} (theta_75 {num("pitch") + hb[0]:.4f}), theta_1c '
          f'{num("cyclic_cosine") + b1c:.4f}, theta_1s {num("cyclic_sine") + b1s:.4f} deg')
    for blade in blades:
        tip[blade + ' relative to the bearing'] = tip[blade] - bearing[blade]
relative = {b: tip[b + ' relative to the bearing'] for b in blades} if bearing else {}
for name, values, unit, published, codes in (('tip elastic torsion', tip, 'deg', TIP_TORSION, CODES_TIP_TORSION),
                                             ('tip elastic torsion relative to the bearing', relative, 'deg',
                                              TIP_TORSION, {}),
                                             ('tip flap', flap, 'mm', TIP_FLAP_MM, CODES_TIP_FLAP_MM)):
    if not values:
        continue
    print(f'\n{name}, {unit}, over the last revolution:')
    for blade in blades:
        lo, plo, hi, phi_hi = extremes(np.array(data['blades'][blade]['psi'][-steps:]) % (2 * math.pi), values[blade])
        print(f'   beam {blade:>3s}: mean {values[blade].mean():+8.3f}, least {lo:+8.3f} at psi {plo:5.1f}, '
              f'greatest {hi:+8.3f} at psi {phi_hi:5.1f}')
    together = np.concatenate([values[b] for b in blades])
    h = harmonics(psi_all, together, 4)
    print(f'   the beams together: mean {h[0]:+.3f}; ' + ', '.join(f'{n}/rev {amp:.3f} at {ph:.0f} deg'
                                                              for n, (amp, ph) in enumerate(h[1:], 1)))
    pp, pv = np.radians([p for p, _ in published]), np.array([v for _, v in published])
    hp = harmonics(pp, pv, 2)
    print(f'   measured, read from the figure (blade 1): mean {pv.mean():+.3f}; least {pv.min():+.2f} at psi '
          f'{published[int(np.argmin(pv))][0]}, greatest {pv.max():+.2f} at psi {published[int(np.argmax(pv))][0]}; '
          + ', '.join(f'{n}/rev {amp:.3f} at {ph:.0f} deg' for n, (amp, ph) in enumerate(hp[1:], 1)))
    for code, points in codes.items():
        cp, cv = np.radians([p for p, _ in points]), np.array([v for _, v in points])
        hc = harmonics(cp, cv, 2)
        print(f'   {code}, read from the figure: mean {cv.mean():+.3f}; least {cv.min():+.2f} at psi '
              f'{points[int(np.argmin(cv))][0]:g}, greatest {cv.max():+.2f} at psi {points[int(np.argmax(cv))][0]:g}; '
              + ', '.join(f'{n}/rev {amp:.3f} at {ph:.0f} deg' for n, (amp, ph) in enumerate(hc[1:], 1)))
together = np.concatenate([lag[b] for b in blades])
print(f'\ntip lag back, mm: the beams together mean {together.mean():+.2f}, least {together.min():+.2f}, greatest '
      f'{together.max():+.2f}; measured, read from the figure, mean about {TIP_LAG_MM_MEAN:+d}, lagged back (the '
      f'figure plots lead positive; Sa et al. note a constant offset of about a third of the chord between the codes '
      f'and the measurement)')
together = np.concatenate([normal[b] for b in blades])
print(f'\nM^2 c_n at r/R = 0.87: the beams together mean {together.mean():.4f}; measured, read from Fig. 4(a), mean about '
      f'{NORMAL_87_MEAN}')
for blade in blades:
    psi = np.array(data['blades'][blade]['psi'][-steps:]) % (2 * math.pi)
    lo, plo, hi, phi_hi = extremes(psi, normal[blade])
    p, part = low_pass(psi, normal[blade], 1, 10)
    plo2, phi2 = math.degrees(p[int(np.argmin(part))]), math.degrees(p[int(np.argmax(part))])
    print(f'   beam {blade:>3s}: mean {normal[blade].mean():.4f}, least {lo:.4f} at psi {plo:5.1f}, greatest {hi:.4f} at '
          f'psi {phi_hi:5.1f}; 1 to 10 per revolution from {part.min():+.4f} at psi {plo2:5.1f} to {part.max():+.4f} at '
          f'psi {phi2:5.1f}')
print('   measured, read from Fig. 4(a): ' + ', '.join(f'{v:.3f} at {p}' for p, v in NORMAL_87))
print('   measured 1 to 10 per revolution, read from Fig. 5(a): ' + ', '.join(f'{v:+.3f} at {p}' for p, v in LOW_PASS_87))
together = np.concatenate([moment[b] for b in blades])
print(f'\nM^2 c_m at r/R = 0.87 about the quarter chord, '
      + ('C_m of the run\'s table' if tabulated else f'C_m {moment_coefficient:g}') + ': the beams together mean '
      f'{together.mean():.5f}, from {together.min():.5f} at psi {math.degrees(psi_all[np.argmin(together)]):.1f} to '
      f'{together.max():.5f} at psi {math.degrees(psi_all[np.argmax(together)]):.1f}; measured, read from Fig. 4(b), '
      f'mean about {MOMENT_87_MEAN}, from about -0.0040 near psi 190 to about -0.0018')
if len(sys.argv) > 3:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import hart_reference  # noqa: E402  (its reader of a C81 table)
    machs, angles, values = hart_reference.c81(sys.argv[3])[1]['cm']
    values = np.array(values, dtype=float)

    def table_moment(alpha, mach):
        """The table's C_m at the angle alpha in radians and the Mach number, linear between its entries."""
        return float(np.interp(math.degrees(alpha), angles, [np.interp(mach, machs, row) for row in values]))
    tabled = []
    for blade in blades:
        alpha, u2 = np.array(data['blades'][blade]['station'][-steps:]).T[:2]
        tabled.append(np.array([m2 * table_moment(a, math.sqrt(m2)) for a, m2 in zip(alpha, u2 / sound**2)]))
    tabled = np.concatenate(tabled)
    print(f'   by the C81 table at the run\'s own angle of attack and Mach number: mean {tabled.mean():.5f}, from '
          f'{tabled.min():.5f} at psi {math.degrees(psi_all[np.argmin(tabled)]):.1f} to {tabled.max():.5f} at psi '
          f'{math.degrees(psi_all[np.argmax(tabled)]):.1f}')
if len(sys.argv) > 4:
    directory = Path(sys.argv[4])

    def blade_files(name, scale):
        """One of DLR's tip files of the blade motion, blade by blade: (azimuth in degrees, value times scale)
        over one revolution, 0 <= psi < 360, since each blade's points at -11 and 379 deg repeat those at 349 and
        19 deg."""
        rows, current = {}, None
        for line in open(directory / name, encoding='latin-1'):
            words = line.split()
            if words and words[0] == 'Blade':
                current = int(words[1])
                rows[current] = []
                continue
            try:
                p, v = float(words[0]), float(words[1])
            except (ValueError, IndexError):
                continue
            if 0 <= p < 360:
                rows[current].append((p, scale * v))
        return {b: np.array(r) for b, r in rows.items()}

    def blades_mean(files):
        """The blades' mean at each azimuth any blade measures, the blades' azimuths within a degree taken as one:
        each blade periodic and linear between its own points, so that a blade without a point there is
        interpolated."""
        azimuths = sorted(p for rows in files.values() for p in rows[:, 0])
        groups = []
        for p in azimuths:
            if groups and p - groups[-1][-1] < 1.0:
                groups[-1].append(p)
            else:
                groups.append([p])
        grid = np.array([np.mean(g) for g in groups])
        return grid, np.mean([np.interp(grid, rows[:, 0], rows[:, 1], period=360) for rows in files.values()], 0)

    def score(label, azimuths, measured, model):
        """The measured mean, and the model less the measurement: its mean and its root mean square about it."""
        d = model(azimuths) - measured
        print(f'      {label}: mean {measured.mean():+.3f}, difference {d.mean():+.3f} '
              f'({np.sqrt(np.mean((d - d.mean())**2)):.3f})')

    print("\nagainst DLR's files (Blade_Motion_Measured): the four blades' mean, the counterpart of the beams' "
          "mean, at the azimuths the blades measure, and each blade at its own; the measured mean, and the beams' "
          "mean less the measurement, its mean and (in brackets) its root mean square about that mean")
    for name, values, unit, file, scale in (('tip elastic torsion', tip, 'deg', 'tors_tip.BL', 1.0),
                                            ('tip elastic torsion relative to the bearing', relative, 'deg',
                                             'tors_tip.BL', 1.0),
                                            ('tip flap', flap, 'mm', 'flap_tip.BL', 20.0),
                                            ('tip lag back', lag, 'mm', 'lag_tip.BL', 20.0)):
        if not values:
            continue
        curves = []
        for blade in blades:
            p = np.degrees(np.array(data['blades'][blade]['psi'][-steps:]) % (2 * math.pi))
            order = np.argsort(p)
            curves.append((p[order], values[blade][order]))

        def model(azimuths):
            return np.mean([np.interp(azimuths, p, v, period=360) for p, v in curves], 0)

        files = blade_files(file, scale)
        grid, mean = blades_mean(files)
        print(f'   {name}, {unit}:')
        score(f"the four blades' mean ({len(grid)} azimuths)", grid, mean, model)
        for b, points in sorted(files.items()):
            score(f'blade {b} ({len(points)} azimuths)', points[:, 0], points[:, 1], model)

"""The inflow of a rotor's wake from a march's lift: a prescribed wake after Beddoes, its vortices trailed from the
blades' lifting lines, and the inflow they induce at the blades, as the program's table wake_inflow.

    python3 -I -B hart_wake.py SERIES_JSON OUT_DIR [PREVIOUS_SETUP RELAXATION]
    python3 -I -B hart_wake.py --momentum OUT_DIR

The series is hart_forward_flight_check.py's of a march (its second argument). Each blade's bound circulation at a
node is Kutta and Joukowski's Gamma = L' / (rho U), L' the lift per unit span and U the section's speed relative to the
air, at the instants of the last revolution; the four blades' values at one azimuth are averaged, the march's
steps a revolution, a multiple of four so that the blades share the azimuths. The lifting line is cut into PANELS
panels from the root cut-out to the tip, closer toward the tip, each of the circulation at its middle; at each
boundary a vortex trails into the wake of strength the circulation of the panel inside it less that of the panel
outside it, the cut-out's and the tip's the panels' own, so that the bound and the trailed vortices close. The shed
vortices, of the circulation's change along the azimuth, are left to the section's unsteady aerodynamics (the
program's entry unsteady). A trailed vortex's point of age phi, released at the blade's azimuth psi_s and the radius
r_0, lies at

    x = r_0 cos psi_s + mu_x phi,   y = r_0 sin psi_s,   z = z_0 - integral of (lambda_i(x, y) - mu_z) dphi,

lengths over R and the induced inflow over Omega R, x aft and z up the shaft, as Beddoes's prescribed wake states it
(Beddoes 1985; Leishman, Principles of Helicopter Aerodynamics, 2006, sec. 10.6): lambda_i = lambda_0 (1 + E x - E
|y|^3) over the disc and 2 lambda_0 (1 - E |y|^3) once the point has left it behind, E = chi / 2, chi = arctan(mu_x /
lambda) the wake's skew and lambda_0 Glauert's mean of the thrust inflow_thrust. z_0 is the blade's height where the
vortex leaves it: the precone's r sin b and the tip's flap w scaled by r / R, from the march's tip at that azimuth.
Each vortex is straight between ages a step of the march apart, of the strength its boundary trailed
when it left the blade, over AGES revolutions of age. Its core is Vatistas's of n = 2, the speed about it Gamma h /
(2 pi sqrt(r_c^4 + h^4)) at the distance h, the core's radius growing with the age as Bhagwat and Leishman state it,
r_c^2 = r_0c^2 + 4 alpha delta nu phi / Omega, alpha 1.25643, delta = 1 + a_1 Gamma / nu, a_1 = 6.5e-5. Its radius at
release r_0c is the larger of 5 per cent of the chord and the spacing of the trailed vortices at its boundary, the
mean width of the panels beside it: each vortex represents the sheet's vorticity over that width, so that nearer
than it its speed is the cut's and not the sheet's, which a core of the spacing's size removes (the sheet regularized
by blobs, Krasny 1986). With cores of 5 per cent of the chord, about 6 mm, a vortex passing a lifting line within
millimetres induced 18 times the mean inflow there; the chord, 121 mm, averages such a passage, which a single point
of the lifting line does not. The other blades' bound vortices induce too; a blade's own does not, at its own lifting
line.

The inflow is the induced velocity down the shaft over Omega R at the middle of each panel and at FINE azimuths a
revolution, a degree apart, so that a vortex's passage near a blade is sampled; its mean and its harmonics to the
sixth, averaged over each pair of neighbouring panels, are the 18 rows of wake_inflow, the program's harmonics above
the sixth zero. A march of 64 steps a revolution resolves the sixth harmonic by about ten steps a period: with the
harmonics to the tenth, six steps a period, the march's steps needed damped Newton iterations and twice the time,
and 36 rows of 20 harmonics doubled the time of the element. The harmonics are the inflow's own, the series
truncated; Lanczos's sigma, sin(x) / x of x = n pi / 7, would smooth the ringing at a vortex's passage but lower the
second harmonic by 13 and the third by 28 per cent. With a previous setup and a relaxation w in (0, 1], the table
is the previous one, to the sixth harmonic, plus w times the change. OUT_DIR receives wake_inflow.txt, the setup's
line, and wake.json, the circulation and the inflow on the grid.

--momentum checks the wake against momentum theory with the blades' uniform circulation of HART-II's thrust, 3300 N:
in hover, over a wake of 40 revolutions, and at mu = 0.15 and HART-II's shaft angle of 4.5 degrees. Between 0.3R and
0.9R, away from the root's and the tip's vortices, the vortices of a uniform circulation induce the momentum inflow
of the annulus the blades sweep, Glauert's lambda_i over sqrt(1 - (r_cut / R)^2); the check prints the ratio of the
wake's mean there to it, and in forward flight the mean coefficient of cos psi there against Drees's k_x lambda_i r/R.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

AIR_DENSITY, CAP_FACE, CHORD, NU = 1.225, 0.44, 0.121, 1.5e-5
PANELS, STEPS, AGES, HARMONICS, FINE = 36, 64, 6, 6, 360
PROGRAM_HARMONICS = 20
ALPHA_L, A1 = 1.25643, 6.5e-5


def panel_radii(root_cut, tip):
    """The panels' boundaries and middles, from the cut-out to the tip, half as wide at the tip as at the cut-out:
    r = r_cut + (R - r_cut) (0.6 s + 0.4 sin(pi s / 2)), s of 0 to 1 in equal steps."""
    s = np.linspace(0.0, 1.0, PANELS + 1)
    edges = root_cut + (tip - root_cut) * (0.6 * s + 0.4 * np.sin(0.5 * math.pi * s))
    return edges, 0.5 * (edges[1:] + edges[:-1])


def glauert(thrust, mu, shaft, omega, tip, density=AIR_DENSITY):
    """Glauert's induced inflow lambda_i, the net inflow lambda and the skew chi of the thrust."""
    ct = thrust / (density * math.pi * tip**2 * (omega * tip)**2)
    mx, mz = mu * math.cos(shaft), mu * math.sin(shaft)
    lam = math.sqrt(ct / 2)
    for _ in range(400):
        lam = 0.5 * lam + 0.5 * (ct / (2 * math.sqrt(mx**2 + lam**2)) - mz)
    lam_i = ct / (2 * math.sqrt(mx**2 + lam**2))
    return ct, lam_i, lam, math.atan2(mx, lam)


def fall_of(r0, psi_s, ages, mu_x, mu_z, lam0, skew):
    """The fall over R, at the age phi, of the vortex point of that age, released at the azimuth psi_s from the radius
    r0 over R in the hub's plane: the integral from 0 to phi of Beddoes's rate along its own path, x = x_0 + mu_x phi
    and y = y_0. Over the disc the rate lambda_0 (1 + E x - E |y|^3) - mu_z is linear in the age, and behind the disc,
    from the age at which x reaches sqrt(1 - y^2), 2 lambda_0 (1 - E |y|^3) - mu_z is constant, E = skew / 2."""
    r0, psi_s, phi = np.broadcast_arrays(r0, psi_s, ages)
    e = skew / 2
    x0, y0 = r0 * np.cos(psi_s), np.abs(r0 * np.sin(psi_s))
    edge = np.sqrt(np.clip(1.0 - y0**2, 0.0, None))
    exit_age = (edge - x0) / mu_x if mu_x > 0 else np.full_like(x0, np.inf)
    inside = np.minimum(phi, exit_age)
    behind = np.clip(phi - exit_age, 0.0, None)
    fall = (lam0 * (1 + e * x0 - e * y0**3) - mu_z) * inside + 0.5 * lam0 * e * mu_x * inside**2
    return fall + (2 * lam0 * (1 - e * y0**3) - mu_z) * behind


def induced(points, a, b, gamma, core):
    """The velocity at the points (P, 3) of straight vortices from a to b (V, 3) of the strengths gamma (V) and the
    cores' radii core (V), Vatistas's core of n = 2: (Gamma / 4 pi) (r1 x r2) (r0 . (e1 - e2)) / (|r0|^2 sqrt(r_c^4 +
    h^4)), h the distance from the vortex's line."""
    v = np.zeros_like(points)
    r0 = b - a
    r0sq = np.einsum('ij,ij->i', r0, r0)
    keep = r0sq > 0
    a, r0, r0sq, gamma, core = a[keep], r0[keep], r0sq[keep], gamma[keep], core[keep]
    group = max(1, int(1.5e6 // max(len(a), 1)))
    for start in range(0, len(points), group):
        p = points[start:start + group]
        r1 = p[:, None, :] - a[None, :, :]
        r2 = r1 - r0[None, :, :]
        cross = np.cross(r1, r2)
        crosssq = np.einsum('ijk,ijk->ij', cross, cross)
        n1 = np.sqrt(np.einsum('ijk,ijk->ij', r1, r1))
        n2 = np.sqrt(np.einsum('ijk,ijk->ij', r2, r2))
        along = (np.einsum('jk,ijk->ij', r0, r1) / np.maximum(n1, 1e-300)
                 - np.einsum('jk,ijk->ij', r0, r2) / np.maximum(n2, 1e-300))
        h4 = (crosssq / r0sq[None, :])**2
        factor = gamma[None, :] / (4 * math.pi) * along / (r0sq[None, :] * np.sqrt(core[None, :]**4 + h4))
        v[start:start + group] = np.einsum('ij,ijk->ik', factor, cross)
    return v


def inflow_of(gamma, edges, middles, heights, mu, shaft, omega, tip, lam0, skew, precone, ages_revs=AGES,
              blades=4, targets=None):
    """The induced inflow down the shaft over Omega R at the panels' middles and at the blade's azimuths targets, by
    default FINE azimuths a revolution, from the bound circulation gamma (STEPS, PANELS) of a blade at the STEPS
    azimuths and the tip's flap heights (STEPS) off the precone's cone: (len(targets), PANELS)."""
    mu_x, mu_z = mu * math.cos(shaft), mu * math.sin(shaft)
    dpsi = 2 * math.pi / STEPS
    ages = dpsi * np.arange(STEPS * ages_revs + 1)
    mid_age = 0.5 * (ages[1:] + ages[:-1])
    # the strength each boundary trailed at each azimuth of release: the inner panel's less the outer panel's
    padded = np.concatenate([np.zeros((STEPS, 1)), gamma, np.zeros((STEPS, 1))], axis=1)
    trailed = padded[:, :-1] - padded[:, 1:]                       # (STEPS, PANELS + 1)
    # the cores' radii at release: the larger of 5 per cent of the chord and the trailed vortices' spacing
    widths = np.diff(edges)
    spacing = np.concatenate([[widths[0]], 0.5 * (widths[1:] + widths[:-1]), [widths[-1]]])
    released = np.maximum(0.05 * CHORD, spacing)                   # (PANELS + 1)
    cosb, sinb = math.cos(precone), math.sin(precone)

    def periodic(table, psi):
        """Linear interpolation of a table over the STEPS azimuths, periodic in the azimuth."""
        u = np.mod(psi, 2 * math.pi) / dpsi
        i = np.floor(u).astype(int) % STEPS
        f = u - np.floor(u)
        if table.ndim > 1:
            return (1 - f)[..., None] * table[i] + f[..., None] * table[(i + 1) % STEPS]
        return (1 - f) * table[i] + f * table[(i + 1) % STEPS]

    def height(r, psi):
        """The lifting line's height at the radius r and the azimuth psi: the precone's and the tip's flap scaled."""
        return r * sinb + (r / tip) * periodic(heights, psi)

    targets = 2 * math.pi * np.arange(FINE) / FINE if targets is None else np.asarray(targets, dtype=float)
    lam = np.zeros((len(targets), PANELS))
    r0 = np.broadcast_to(edges[:, None], (PANELS + 1, len(ages)))
    for m, psi in enumerate(targets):
        a_all, b_all, g_all, c_all = [], [], [], []
        for k in range(blades):
            psi_k = psi + k * 2 * math.pi / blades
            # the point of age phi of each boundary's vortex left the blade at psi_k - phi, from the lifting line's
            # height there, and has moved aft with the stream and fallen along its own path since
            psi_s = psi_k - ages[None, :]
            fall = fall_of(r0 * cosb / tip, psi_s, ages, mu_x, mu_z, lam0, skew)
            paths = np.stack([r0 * cosb * np.cos(psi_s) + tip * mu_x * ages[None, :], r0 * cosb * np.sin(psi_s),
                              height(r0, psi_s) - tip * fall], axis=-1)
            strength = periodic(trailed, psi_k - mid_age).T             # (PANELS + 1, A - 1)
            g = strength.reshape(-1)
            age = np.broadcast_to(mid_age[None, :], strength.shape).reshape(-1)
            first = np.broadcast_to(released[:, None], strength.shape).reshape(-1)
            a_all.append(paths[:, :-1, :].reshape(-1, 3))
            b_all.append(paths[:, 1:, :].reshape(-1, 3))
            g_all.append(g)
            c_all.append(np.sqrt(first**2 + 4 * ALPHA_L * (1 + A1 * np.abs(g) / NU) * NU * age / omega))
            if k > 0:
                # another blade's bound vortex, outward along its span
                line = np.stack([edges * cosb * math.cos(psi_k), edges * cosb * math.sin(psi_k),
                                 height(edges, np.full_like(edges, psi_k))], axis=1)
                a_all.append(line[:-1])
                b_all.append(line[1:])
                g_all.append(periodic(gamma, np.array(psi_k)))
                c_all.append(np.full(PANELS, 0.05 * CHORD))
        here = np.stack([middles * cosb * math.cos(psi), middles * cosb * math.sin(psi),
                         height(middles, np.full_like(middles, psi))], axis=1)
        v = induced(here, np.concatenate(a_all), np.concatenate(b_all), np.concatenate(g_all), np.concatenate(c_all))
        lam[m] = -v[:, 2] / (omega * tip)
    return lam


def lattice_inflow_of(gamma, edges, middles, heights, mu, shaft, omega, tip, lam0, skew, precone, chord, lead,
                      parts=('trailed', 'shed'), ages_revs=AGES, blades=4, targets=None):
    """The induced inflow down the shaft over Omega R of the closed lattice of the blades' rings, (len(targets),
    PANELS), as inflow_of states it otherwise. Each panel's wake is a chain of rings released from the trailing edge,
    (3/4) c + lead behind the lifting line: ring 0 is the bound vortex, its legs along the chord to the trailing edge
    and the wake to the first node, released a quarter step ago (Katz and Plotkin's rule for the latest shed vortex);
    ring m, from node m to node m + 1, released (m - 3/4) and (m + 1/4) steps ago, has the circulation the panel bound
    m steps ago. Where two rings meet, the trailed vortex along a boundary carries the inner panel's ring less the
    outer's, and the shed vortex along a node, outward, ring m less ring m - 1, the circulation's change in that step
    (Kelvin), so that no vortex ends in the air (Helmholtz). The trailed vortices and the other blades' bound vortices
    induce at the lifting line, as in inflow_of; the shed vortices, every blade's, induce at three quarters of the chord,
    c / 2 + lead behind it, where the program reads the angle of attack, the lumped vortex's point (Pistolesi), so that
    the circulation lags the angle as Theodorsen's lift deficiency states. A shed vortex's core at release is 5 per
    cent of the chord, growing as a trailed vortex's. parts selects 'trailed' and 'shed'; the trailed alone is the
    lattice's geometry without the shed vortices, a diagnostic."""
    mu_x, mu_z = mu * math.cos(shaft), mu * math.sin(shaft)
    dpsi = 2 * math.pi / STEPS
    count = int(round(STEPS * ages_revs))
    # the nodes' ages since they left the trailing edge: now, a quarter step, and a step apart after it
    tau = np.concatenate([[0.0], dpsi * (np.arange(1, count + 1) - 0.75)])
    widths = np.diff(edges)
    spacing = np.concatenate([[widths[0]], 0.5 * (widths[1:] + widths[:-1]), [widths[-1]]])
    released = np.maximum(0.05 * chord, spacing)
    cosb, sinb = math.cos(precone), math.sin(precone)
    behind_edge, behind_point = 0.75 * chord + lead, 0.5 * chord + lead

    def periodic(table, psi):
        """Linear interpolation of a table over the STEPS azimuths, periodic in the azimuth."""
        u = np.mod(psi, 2 * math.pi) / dpsi
        i = np.floor(u).astype(int) % STEPS
        f = u - np.floor(u)
        if table.ndim > 1:
            return (1 - f)[..., None] * table[i] + f[..., None] * table[(i + 1) % STEPS]
        return (1 - f) * table[i] + f * table[(i + 1) % STEPS]

    def height(r, psi):
        """The lifting line's height at the radius r and the azimuth psi: the precone's and the tip's flap scaled."""
        return r * sinb + (r / tip) * periodic(heights, psi)

    def cores(first, strength, age):
        """The cores' radii at the ages, from their radii at release, as Bhagwat and Leishman state their growth."""
        return np.sqrt(first**2 + 4 * ALPHA_L * (1 + A1 * np.abs(strength) / NU) * NU * age / omega)

    targets = 2 * math.pi * np.arange(FINE) / FINE if targets is None else np.asarray(targets, dtype=float)
    lam = np.zeros((len(targets), PANELS))
    r0 = edges[:, None]
    rc = r0 * cosb
    mid_tau = np.broadcast_to(0.5 * (tau[1:] + tau[:-1])[None, :], (PANELS + 1, count))
    shed_tau = np.broadcast_to(tau[None, 1:count], (PANELS, count - 1))
    for m, psi in enumerate(targets):
        trailed, shed = [], []
        for k in range(blades):
            psi_k = psi + k * 2 * math.pi / blades
            # where the trailing edge was when each node left it, moved aft with the stream and fallen since
            psi_s = psi_k - tau[None, :]
            x_edge = rc * np.cos(psi_s) + behind_edge * np.sin(psi_s)
            y_edge = rc * np.sin(psi_s) - behind_edge * np.cos(psi_s)
            fall = fall_of(np.hypot(x_edge, y_edge) / tip, np.arctan2(y_edge, x_edge), tau[None, :], mu_x, mu_z, lam0,
                           skew)
            nodes = np.stack([x_edge + tip * mu_x * tau[None, :], y_edge, height(r0, psi_s) - tip * fall], axis=-1)
            lifting = np.stack([rc[:, 0] * math.cos(psi_k), rc[:, 0] * math.sin(psi_k),
                                height(edges, np.full_like(edges, psi_k))], axis=1)
            # ring j's circulation, the panel's j steps before; each boundary trails the inner ring less the outer
            rings = periodic(gamma, psi_k - dpsi * np.arange(count))
            padded = np.concatenate([np.zeros((count, 1)), rings, np.zeros((count, 1))], axis=1)
            trail = (padded[:, :-1] - padded[:, 1:]).T
            if 'trailed' in parts:
                trailed.append((lifting, nodes[:, 0, :], trail[:, 0], cores(released, trail[:, 0], 0.0)))
                trailed.append((nodes[:, :-1, :].reshape(-1, 3), nodes[:, 1:, :].reshape(-1, 3), trail.reshape(-1),
                                cores(np.broadcast_to(released[:, None], trail.shape), trail, mid_tau).reshape(-1)))
                if k > 0:
                    # another blade's bound vortex, ring 0's leading edge, outward along its span
                    trailed.append((lifting[:-1], lifting[1:], rings[0], np.full(PANELS, 0.05 * chord)))
            if 'shed' in parts:
                change = (rings[1:] - rings[:-1]).T
                shed.append((nodes[:-1, 1:count, :].reshape(-1, 3), nodes[1:, 1:count, :].reshape(-1, 3),
                             change.reshape(-1), cores(0.05 * chord, change, shed_tau).reshape(-1)))
        here = np.stack([middles * cosb * math.cos(psi), middles * cosb * math.sin(psi),
                         height(middles, np.full_like(middles, psi))], axis=1)
        v = np.zeros_like(here)
        for group, point in ((trailed, here), (shed, here + behind_point * np.array([math.sin(psi), -math.cos(psi),
                                                                                       0.0]))):
            if group:
                v += induced(point, *(np.concatenate([np.asarray(g[j], dtype=float).reshape(-1, 3) if j < 2 else
                                                      np.asarray(g[j], dtype=float).reshape(-1) for g in group])
                                      for j in range(4)))
        lam[m] = -v[:, 2] / (omega * tip)
    return lam


def fourier(lam):
    """The mean and the coefficients of cos n psi and sin n psi, n of 1 to HARMONICS, of lam (M, PANELS) at M equal
    azimuths over a revolution: the rows' columns after the radius, (PANELS, 2 HARMONICS + 1)."""
    m = lam.shape[0]
    psi = 2 * math.pi * np.arange(m) / m
    cols = [lam.mean(0)]
    for n in range(1, HARMONICS + 1):
        cols.append(2 / m * (np.cos(n * psi)[:, None] * lam).sum(0))
        cols.append(2 / m * (np.sin(n * psi)[:, None] * lam).sum(0))
    return np.stack(cols, axis=1)


def evaluate(table_rows, psi):
    """The table's inflow at its rows' radii and the azimuths psi: (len(psi), rows)."""
    out = np.tile(table_rows[:, 1], (len(psi), 1))
    for n in range(1, HARMONICS + 1):
        out += np.cos(n * psi)[:, None] * table_rows[:, 2 * n] + np.sin(n * psi)[:, None] * table_rows[:, 2 * n + 1]
    return out


def table_line(rows):
    """The setup's line of wake_inflow, a row a radius, the program's harmonics above HARMONICS zero."""
    padded = np.column_stack([rows, np.zeros((len(rows), 2 * (PROGRAM_HARMONICS - HARMONICS)))])
    return 'wake_inflow = ' + ', '.join(' '.join(f'{v:.4f}' if j == 0 else f'{v:.6e}' for j, v in enumerate(row))
                                        for row in padded)


def read_table(setup_path):
    """wake_inflow's rows from a setup file to the harmonic HARMONICS, or None."""
    for line in Path(setup_path).read_text().splitlines():
        if line.split('=')[0].strip() == 'wake_inflow':
            rows = np.array([[float(v) for v in r.split()] for r in line.split('=', 1)[1].split(',')])
            return rows[:, :2 * HARMONICS + 2]
    return None


def circulation(series, edges, middles):
    """The bound circulation at the panels' middles over the STEPS azimuths, the four blades averaged at each azimuth,
    and the tip's heights w at those azimuths, from a march's series."""
    nodes = np.array(series['nodes'])
    density = float(series.get('air_density', AIR_DENSITY))
    psi_grid = 2 * math.pi * np.arange(STEPS) / STEPS
    gamma = np.zeros((STEPS, PANELS))
    heights = np.zeros(STEPS)
    count = np.zeros(STEPS)
    for blade, s in series['blades'].items():
        psis = np.mod(np.array(s['bound_psi']), 2 * math.pi)
        lift = np.array(s['bound_lift'])
        speed = np.array(s['bound_speed'])
        g_nodes = np.where(nodes[None, :] >= CAP_FACE, lift / (density * np.maximum(speed, 1e-9)), 0.0)
        tip_w = np.array(s['tip_w'])[-len(psis):]
        for i, p in enumerate(psis):
            m = int(round(p / (2 * math.pi / STEPS))) % STEPS
            if abs(p - psi_grid[m]) > 1e-6 and abs(abs(p - psi_grid[m]) - 2 * math.pi) > 1e-6:
                raise SystemExit(f'hart_wake: the azimuth {math.degrees(p):.6f} lies off the grid of {STEPS}')
            gamma[m] += np.interp(middles, nodes, g_nodes[i])
            heights[m] += tip_w[i]
            count[m] += 1
    if np.any(count == 0):
        raise SystemExit('hart_wake: an azimuth of the grid has no sample')
    return gamma / count[:, None], heights / count


def momentum_checks(out):
    """The wake against momentum theory, in hover and at mu = 0.15, with a uniform circulation."""
    tip, omega, thrust = 2.0, 109.0, 3300.0
    edges, middles = panel_radii(CAP_FACE, tip)
    widths = np.diff(edges)
    band = (middles >= 0.3 * tip) & (middles <= 0.9 * tip)
    weight = middles[band] * widths[band]
    annulus = 1 / math.sqrt(1 - (CAP_FACE / tip)**2)
    results = {}
    for name, mu, shaft, revs in (('hover', 0.0, 0.0, 40), ('forward', 0.15, math.radians(4.5), AGES)):
        ct, lam_i, lam, chi = glauert(thrust, mu, shaft, omega, tip)
        # the uniform circulation whose lift over four blades is the thrust: T = 4 rho Omega Gamma sum r dr
        g0 = thrust / (4 * AIR_DENSITY * omega * np.sum(middles * widths))
        gamma = np.full((STEPS, PANELS), g0)
        lam_w = inflow_of(gamma, edges, middles, np.zeros(STEPS), mu, shaft, omega, tip, lam_i, chi, 0.0,
                          ages_revs=revs, targets=[0.0] if mu == 0 else None)
        rows = fourier(np.tile(lam_w[0], (FINE, 1)) if mu == 0 else lam_w)
        mean = float((rows[band, 0] * weight).sum() / weight.sum())
        entry = {'momentum_induced': lam_i, 'annulus_induced': lam_i * annulus, 'wake_mean': mean,
                 'ratio': mean / (lam_i * annulus), 'circulation': g0}
        line = (f'{name}: Glauert lambda_i {lam_i:.5f}, of the annulus {lam_i * annulus:.5f}; the wake\'s mean over '
                f'0.3R to 0.9R {mean:.5f}, ratio {mean / (lam_i * annulus):.3f}')
        if mu > 0:
            mx = mu * math.cos(shaft)
            kx = (4 / 3) * (1 - math.cos(chi) - 1.8 * mx**2) / math.sin(chi)
            cosine = float((rows[band, 1] / (middles[band] / tip) * weight).sum() / weight.sum())
            entry.update({'cosine_over_r': cosine, 'drees_cosine_over_r': kx * lam_i})
            line += f'; cos psi over r/R {cosine:.5f} against Drees\'s {kx * lam_i:.5f}'
        results[name] = entry
        print(line)
    Path(out).mkdir(parents=True, exist_ok=True)
    Path(out, 'momentum.json').write_text(json.dumps(results, indent=1))


def lumped_deficiency(n, radius, chord, wake_steps):
    """The lumped vortex's lift deficiency at the n-th harmonic of the revolution and the radius, its shed vortices
    where lattice_inflow_of places them, the latest a quarter step behind the trailing edge and the others a step
    apart, and read at three quarters of the chord, a quarter chord ahead of the edge: Gamma = pi c (U alpha + the
    shed vortices' upwash), so that Gamma / (pi c U alpha) = 1 / (1 - W), W = (c / 2) sum over m of (e^(-i m theta) -
    e^(-i (m - 1) theta)) / d_m, theta = n 2 pi / STEPS, d_m = c / 4 + (m - 3/4) r 2 pi / STEPS."""
    dpsi = 2 * math.pi / STEPS
    m = np.arange(1, wake_steps + 1)
    d = 0.25 * chord + (m - 0.75) * radius * dpsi
    w = 0.5 * chord * np.sum((np.exp(-1j * m * n * dpsi) - np.exp(-1j * (m - 1) * n * dpsi)) / d)
    return 1 / (1 - w)


def shed_checks(out):
    """The shed vortices against Theodorsen's lift deficiency C(k) = H1(k) / (H1(k) + i H0(k)), k = n c / (2 r) the
    reduced frequency of the n-th harmonic at the radius r: in two dimensions, the lumped vortex with the lattice's
    placement of the shed vortices over AGES revolutions and over 200, at 0.44, 1.5, 1.74 and 2.0 m; in three,
    lattice_inflow_of's shed vortices alone, of one blade in hover over one revolution of wake, of a circulation
    uniform along the span with one harmonic, the induced angle's harmonic at the panel nearest 1.5 m against the
    two-dimensional sum of the same revolution."""
    from scipy.special import hankel2
    chord, lead, tip, omega = 0.121, 0.00535, 2.0, 109.0
    results = {'two_dimensions': [], 'three_dimensions': []}
    print('two dimensions: |C| and its phase, deg, Theodorsen against the lumped vortex over 6 and 200 revolutions')
    for radius in (0.44, 1.5, 1.74, 2.0):
        for n in range(1, HARMONICS + 1):
            k = n * chord / (2 * radius)
            exact = hankel2(1, k) / (hankel2(1, k) + 1j * hankel2(0, k))
            short, long = (lumped_deficiency(n, radius, chord, STEPS * revs) for revs in (AGES, 200))
            results['two_dimensions'].append({'radius': radius, 'n': n, 'k': k, 'theodorsen': [exact.real, exact.imag],
                                              'lumped_6': [short.real, short.imag],
                                              'lumped_200': [long.real, long.imag]})
            print(f'  r {radius:.2f} m, n {n}, k {k:.4f}: ' + ', '.join(
                f'{abs(c):.4f} at {math.degrees(np.angle(c)):+.2f}' for c in (exact, short, long)))
    edges, middles = panel_radii(CAP_FACE, tip)
    psi = 2 * math.pi * np.arange(STEPS) / STEPS
    lam0 = glauert(3300.0, 0.0, 0.0, omega, tip)[1]
    near = int(np.argmin(np.abs(middles - 1.5)))
    print(f'three dimensions: one blade in hover, one revolution of wake, the panel at {middles[near]:.4f} m; '
          f'the induced angle\'s W against the two-dimensional sum, and |C| and its phase, deg, of both')
    for n in range(1, HARMONICS + 1):
        g1 = 1.0
        gamma = np.tile((3.0 + g1 * np.cos(n * psi))[:, None], (1, PANELS))
        lam = lattice_inflow_of(gamma, edges, middles, np.zeros(STEPS), 0.0, 0.0, omega, tip, lam0, 0.0, 0.0, chord,
                                lead, parts=('shed',), ages_revs=1, blades=1)
        rows = fourier(lam)
        hat = rows[near, 2 * n - 1] - 1j * rows[near, 2 * n]
        w3 = -hat * omega * tip * math.pi * chord / g1
        c2 = lumped_deficiency(n, middles[near], chord, STEPS)
        w2 = 1 - 1 / c2
        c3 = 1 / (1 - w3)
        results['three_dimensions'].append({'n': n, 'radius': float(middles[near]), 'w_3d': [w3.real, w3.imag],
                                            'w_2d': [w2.real, w2.imag]})
        print(f'  n {n}: W {w3.real:+.4f} {w3.imag:+.4f}i against {w2.real:+.4f} {w2.imag:+.4f}i; '
              f'|C| {abs(c3):.4f} at {math.degrees(np.angle(c3)):+.2f} against {abs(c2):.4f} at '
              f'{math.degrees(np.angle(c2)):+.2f}')
    Path(out).mkdir(parents=True, exist_ok=True)
    Path(out, 'shed_check.json').write_text(json.dumps(results, indent=1))


def axis_lead(series, series_path):
    """The elastic axis's lead of the quarter chord, from the series or else from the march's setup beside it."""
    if 'axis_lead' in series:
        return float(series['axis_lead'])
    setup = Path(series_path).parent / 'setup.txt'
    if setup.exists():
        for line in setup.read_text().splitlines():
            if line.split('=')[0].strip() == 'axis_lead':
                return float(line.split('=', 1)[1])
    raise SystemExit('hart_wake: the shed vortices need axis_lead, in the series or in the setup beside it')


def main():
    flags = {a for a in sys.argv[1:] if a.startswith('--')}
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    if '--momentum' in flags:
        momentum_checks(args[0])
        return
    if '--shed-check' in flags:
        shed_checks(args[0])
        return
    global STEPS
    series = json.loads(Path(args[0]).read_text())
    STEPS = int(series['steps'])
    out = Path(args[1])
    out.mkdir(parents=True, exist_ok=True)
    tip, omega, root = series['tip'], series['speed'], series['root']
    mu, shaft, precone = series['advance_ratio'], math.radians(series['shaft_angle']), math.radians(series['precone'])
    density = float(series.get('air_density', AIR_DENSITY))
    ct, lam_i, lam, chi = glauert(series['inflow_thrust'], mu, shaft, omega, tip, density)
    edges, middles = panel_radii(max(CAP_FACE, root), tip)
    gamma, heights = circulation(series, edges, middles)
    if '--shed' in flags or '--lattice' in flags:
        parts = ('trailed', 'shed') if '--shed' in flags else ('trailed',)
        lam_w = lattice_inflow_of(gamma, edges, middles, heights, mu, shaft, omega, tip, lam_i, chi, precone,
                                  float(series['chord']), axis_lead(series, args[0]), parts=parts)
        print(f'the closed lattice of rings, {" and ".join(parts)} vortices')
    else:
        lam_w = inflow_of(gamma, edges, middles, heights, mu, shaft, omega, tip, lam_i, chi, precone)
    rows = np.column_stack([middles, fourier(lam_w)])
    # each pair of neighbouring panels averaged, at the mean of their middles
    rows = 0.5 * (rows[0::2] + rows[1::2])
    if len(args) > 3:
        previous = read_table(args[2])
        w = float(args[3])
        # the setup's radii are written to 4 decimals
        if previous is None or previous.shape != rows.shape or not np.allclose(previous[:, 0], rows[:, 0], rtol=0.0,
                                                                                atol=1e-3):
            raise SystemExit(f'hart_wake: the previous setup {args[2]} has no table of the same rows to relax')
        change = rows[:, 1:] - previous[:, 1:]
        rows[:, 1:] = previous[:, 1:] + w * change
        print(f'relaxed by {w}: the largest change of a coefficient {np.max(np.abs(change)):.3e}')
    psi = 2 * math.pi * np.arange(FINE) / FINE
    widths = np.diff(edges)
    pairs = 0.5 * (middles[0::2] + middles[1::2])
    pair_widths = widths[0::2] + widths[1::2]
    mean = float((rows[:, 1] * pairs * pair_widths).sum() / (pairs * pair_widths).sum())
    print(f'Glauert lambda_i {lam_i:.5f}, skew {math.degrees(chi):.2f} deg; the wake\'s mean over the disc {mean:.5f}; '
          f'the circulation\'s mean {gamma.mean():.4f} m^2/s, greatest {gamma.max():.4f} m^2/s')
    (out / 'wake_inflow.txt').write_text(table_line(rows) + '\n')
    (out / 'wake.json').write_text(json.dumps({
        'edges': edges.tolist(), 'middles': middles.tolist(), 'psi': psi.tolist(),
        'circulation': np.round(gamma, 6).tolist(), 'heights': np.round(heights, 6).tolist(),
        'inflow': np.round(lam_w, 7).tolist(), 'table_radii': rows[:, 0].tolist(),
        'table_inflow': np.round(evaluate(rows, psi), 7).tolist(),
        'glauert_induced': lam_i, 'skew_deg': math.degrees(chi), 'wake_mean': mean}))


if __name__ == '__main__':
    main()

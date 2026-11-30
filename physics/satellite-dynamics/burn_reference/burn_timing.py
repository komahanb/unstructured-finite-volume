"""Burn timing for orbit keeping: an independent reference for satellite_dynamics with study = burn.

The spacecraft's centre of mass in the Earth's gravity with J2, the air's drag and the burn's thrust:
    r'' = -mu r / |r|^3 + a_J2(r) + (F_air + F_burn) / m,
    a_J2 = -(3/2) J2 mu R^2 / |r|^5 (x (1 - 5 z^2/r^2), y (1 - 5 z^2/r^2), z (3 - 5 z^2/r^2)),
    F_air = -(1/2) rho(r) (C_D A) |v_rel| v_rel, v_rel = v - w_E z x r, rho = rho_0 exp(-(|r| - R - h_ref) / H),
    F_burn = A sin^2(pi (t - s) / l) e_x for s <= t <= s + l, e_x the body's x.
The design is the thrust A within [0, A_max], the start s and the length l, with s >= 0, s + l <= T and l within
[l_min, l_max]. The objective is the impulse A l / 2. The law is that the work of the load over the flight,
W = int (F_air + F_burn) . v dt, is at least the energy's gain (0 recovers the energy the air removes).

The inputs are the program's record of the flight without the burn (satellite_dynamics.jsonl): the planet's
constants, the start's place and velocity, the spacecraft's mass, the setup's air, and the body's attitude at the
recorded instants, from which e_x is interpolated by a cubic spline of the Euler parameters, normalized (with --nadir,
e_x is the local horizontal along the motion). The
drag area C_D A is the one fitted constant: the drag's work over the flight without the burn equals the program's.
No other result of the program enters.

Integration: DOP853 (SciPy), relative tolerance 1e-12, the flight split at the burn's ends. The optimum: at a
thrust at its limit, the start and the length that solve dW/ds = 0 and W = gain (Newton on central differences);
then the multipliers of the active laws, the energy's and the thrust's bound, by least squares on the gradients of
the three fractions A / A_max, s / T and l / T, the objective and the law scaled as the program scales them, so that
a positive multiplier of the thrust's bound confirms that the bound is active. SLSQP from the burn stated, on the
same fractions, is a cross-check: the split of an impulse between thrust and length moves the work at second order,
so that SLSQP may stop short along it.

    python3 -I burn_timing.py <record of the flight without the burn> --burn 0.004 1500 600 --thrust-limit 0.005
"""
import sys, json, argparse
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
from scipy.interpolate import CubicSpline


def load(path):
    recs = [json.loads(line) for line in open(path)]
    pick = lambda kind: [r for r in recs if r['record'] == kind]
    setup, planet, craft = pick('setup')[0], pick('planet')[0], pick('spacecraft')[0]
    inst, balance = pick('instant'), pick('balance')[0]
    return dict(setup=setup, mu=planet['gravitational_parameter'], R=planet['equatorial_radius'], J2=planet['j2'],
                wE=planet['rate'], m=craft['mass'], t=np.array([r['t'] for r in inst]),
                q=np.array([r['euler'] for r in inst]), r0=np.array(inst[0]['place'], float),
                v0=np.array(inst[0]['velocity'], float), work=balance['work'],
                speed=np.array([r['speed'] for r in inst]), altitude=np.array([r['altitude'] for r in inst]))


def body_x(q):
    """The first column of the rotation of the Euler parameters (scalar first), the body's x in the Earth's axes."""
    q0, q1, q2, q3 = q
    return np.array([q0 * q0 + q1 * q1 - q2 * q2 - q3 * q3, 2 * (q1 * q2 + q0 * q3), 2 * (q1 * q3 - q0 * q2)])


class Flight:
    def __init__(self, d, cda, nadir=False):
        self.__dict__.update(d)
        s = d['setup']
        self.rho0, self.href, self.H = s['air_density'], 1000 * s['reference_height'], 1000 * s['scale_height']
        self.cda, self.nadir = cda, nadir
        self.attitude = CubicSpline(self.t, self.q, axis=0)

    def ex(self, t, r, v):
        if self.nadir:
            along = np.cross(np.cross(r, v), r)
            return along / np.linalg.norm(along)
        q = self.attitude(t)
        return body_x(q / np.linalg.norm(q))

    def rhs(self, t, y, burn):
        r, v = y[:3], y[3:6]
        rn = np.linalg.norm(r)
        z2 = (r[2] / rn) ** 2
        a = -self.mu * r / rn ** 3
        a += (-1.5 * self.J2 * self.mu * self.R ** 2 / rn ** 5) * np.array(
            [r[0] * (1 - 5 * z2), r[1] * (1 - 5 * z2), r[2] * (3 - 5 * z2)])
        vrel = v - self.wE * np.array([-r[1], r[0], 0.0])
        rho = self.rho0 * np.exp(-(rn - self.R - self.href) / self.H)
        f_air = -0.5 * rho * self.cda * np.linalg.norm(vrel) * vrel
        A, s, l = burn
        f_burn = np.zeros(3)
        if A > 0 and l > 0 and s <= t <= s + l:
            f_burn = A * np.sin(np.pi * (t - s) / l) ** 2 * self.ex(t, r, v)
        return np.concatenate([v, a + (f_air + f_burn) / self.m, [f_air @ v, f_burn @ v, np.linalg.norm(f_burn)]])

    def energy(self, y):
        r, v = y[:3], y[3:6]
        rn = np.linalg.norm(r)
        u = -self.mu / rn + self.mu * self.J2 * self.R ** 2 * (3 * (r[2] / rn) ** 2 - 1) / (2 * rn ** 3)
        return self.m * (0.5 * v @ v + u)

    def fly(self, burn, T, dense=False):
        A, s, l = burn
        edges = sorted({0.0, min(max(s, 0.0), T), min(max(s + l, 0.0), T), T})
        y = np.concatenate([self.r0, self.v0, [0.0, 0.0, 0.0]])
        pieces = []
        for a, b in zip(edges[:-1], edges[1:]):
            if b > a:
                sol = solve_ivp(self.rhs, (a, b), y, method='DOP853', rtol=1e-12, atol=1e-9, args=(burn,),
                                dense_output=dense)
                y = sol.y[:, -1]
                pieces.append(sol)
        return (y, pieces) if dense else y


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('record')
    ap.add_argument('--burn', type=float, nargs=3, default=[0.004, 1500.0, 600.0], help='the start: A (N), s, l (s)')
    ap.add_argument('--thrust-limit', type=float, default=0.005)
    ap.add_argument('--lengths', type=float, nargs=2, default=[100.0, 2000.0])
    ap.add_argument('--gain', type=float, default=0.0)
    ap.add_argument('--nadir', action='store_true')
    ap.add_argument('--sweep', type=int, default=25)
    ap.add_argument('--out', default='')
    o = ap.parse_args()
    d = load(o.record)
    T = d['t'][-1]
    a_semi = (d['R'] + 1000 * d['setup']['altitude']) / (1 - d['setup']['eccentricity'])
    v_circ = np.sqrt(d['mu'] / a_semi)

    # the drag area: the drag's work over the flight without the burn equals the program's
    unit = Flight(d, 1.0, o.nadir).fly((0.0, 0.0, 0.0), T)
    cda = d['work'] / unit[6]
    fl = Flight(d, cda, o.nadir)
    y0, p0 = fl.fly((0.0, 0.0, 0.0), T, dense=True)
    tt = np.linspace(0, T, 60001)
    yy = np.concatenate([p.sol(tt[(tt >= p.t[0]) & (tt <= p.t[-1])]) for p in p0], axis=1)
    t_perigee = tt[np.argmin(np.linalg.norm(yy[:3], axis=0))]
    t_fastest = tt[np.argmax(np.linalg.norm(yy[3:6], axis=0))]
    print(f'fitted C_D A {cda:.6f} m^2; the drag work without the burn {y0[6]:.6f} J (program {d["work"]:.6f}); '
          f'energy change {fl.energy(y0) - fl.energy(np.concatenate([d["r0"], d["v0"]])):.6f} J')
    print(f'perigee (least radius) at {t_perigee:.2f} s, greatest speed at {t_fastest:.2f} s; the program\'s records: least altitude at '
          f'{d["t"][np.argmin(d["altitude"])]:.2f} s, greatest speed at {d["t"][np.argmax(d["speed"])]:.2f} s')

    Amax, (lmin, lmax) = o.thrust_limit, o.lengths
    I_s = 0.5 * o.burn[0] * o.burn[2]
    E_s = I_s * v_circ
    cache = {}

    def run(x):
        key = tuple(np.round(x, 15))
        if key not in cache:
            cache[key] = fl.fly((Amax * x[0], T * x[1], T * x[2]), T)
        return cache[key]

    J = lambda x: Amax * x[0] * T * x[2] / 2 / I_s
    g_energy = lambda x: (run(x)[6] + run(x)[7] - o.gain) / E_s
    h = 1e-6

    def grad(f, x):
        e = np.eye(3)
        return np.array([(f(x + h * e[k]) - f(x - h * e[k])) / (2 * h) for k in range(3)])

    cons = [{'type': 'ineq', 'fun': g_energy, 'jac': lambda x: grad(g_energy, x)},
            {'type': 'ineq', 'fun': lambda x: 1 - x[1] - x[2], 'jac': lambda x: np.array([0.0, -1.0, -1.0])}]
    bounds = [(0.0, 1.0), (0.0, 1.0), (lmin / T, lmax / T)]
    x0 = np.array([o.burn[0] / Amax, o.burn[1] / T, o.burn[2] / T])
    print(f'start: impulse {I_s:.6f} N s, the energy law {g_energy(x0):+.6f} (in units of {E_s:.3f} J)')
    # the optimum at the thrust's limit: dW/ds = 0 and W = gain, Newton on central differences
    W = lambda s, l: fl.fly((Amax, s, l), T)[6:8].sum()
    l = 2 * (o.gain - y0[6]) / (Amax * d['speed'].max())
    s = t_fastest - l / 2
    for it in range(30):
        hs = 0.05
        F = np.array([(W(s + hs, l) - W(s - hs, l)) / (2 * hs), W(s, l) - o.gain])
        Jm = np.array([[(W(s + hs, l) - 2 * W(s, l) + W(s - hs, l)) / hs ** 2,
                        (W(s + hs, l + hs) - W(s + hs, l - hs) - W(s - hs, l + hs) + W(s - hs, l - hs)) / (4 * hs ** 2)],
                       [F[0], (W(s, l + hs) - W(s, l - hs)) / (2 * hs)]])
        step = np.linalg.solve(Jm, -F)
        s, l = s + step[0], l + step[1]
        if np.max(np.abs(step)) < 1e-7:
            break
    print(f'Newton at the thrust\'s limit: {it + 1} iterates, last step {np.max(np.abs(step)):.1e} s')
    x = np.array([1.0, s / T, l / T])
    res = minimize(J, x0, jac=lambda x: grad(J, x), method='SLSQP', bounds=bounds, constraints=cons,
                   options={'ftol': 1e-14, 'maxiter': 300})
    xs = res.x
    print(f'SLSQP from the burn stated: {res.message} after {res.nit} iterates: thrust {Amax * xs[0]:.9f} N, start '
          f'{T * xs[1]:.6f} s, length {T * xs[2]:.6f} s, middle {T * (xs[1] + xs[2] / 2):.6f} s, impulse '
          f'{Amax * xs[0] * T * xs[2] / 2:.9f} N s')
    A, s, l = Amax * x[0], T * x[1], T * x[2]
    y = run(x)
    v_eff = y[7] / y[8]
    # the multipliers of the active laws: grad J = mu_E grad g_E + mu_A grad (1 - x_0)
    G = np.column_stack([grad(g_energy, x), [-1.0, 0.0, 0.0]])
    mu, *_ = np.linalg.lstsq(G, grad(J, x), rcond=None)
    stationarity = np.linalg.norm(grad(J, x) - G @ mu)
    print(f'found: thrust {A:.9f} N, start {s:.6f} s, length {l:.6f} s, middle {s + l / 2:.6f} s')
    print(f'impulse {A * l / 2:.9f} N s (integrated {y[8]:.9f}), work {y[6] + y[7]:.6f} J '
          f'(burn {y[7]:.6f}, air {y[6]:.6f})')
    print(f'effective speed of the burn {v_eff:.4f} m/s; circular speed of the semi-major axis {v_circ:.4f} m/s; '
          f'their ratio {v_circ / v_eff:.9f}')
    print(f'multipliers: energy law {mu[0]:.9f}, thrust bound {mu[1]:.6e}; stationarity residual {stationarity:.2e}')

    # the work over the start at the thrust and length found, greatest where the burn is centred on the peak of speed
    starts = np.linspace(0.0, T - l, o.sweep)
    works = np.array([fl.fly((A, st, l), T)[6:8].sum() for st in starts])
    k = int(np.argmax(works))
    lo, hi = max(k - 2, 0), min(k + 3, len(starts))
    c = np.polyfit(starts[lo:hi], works[lo:hi], 2)
    s_peak = -c[1] / (2 * c[0])
    print(f'sweep of the start at (A, l) found: the work peaks at start {s_peak:.3f} s, middle {s_peak + l / 2:.3f} s '
          f'(quadratic through the 5 nearest of {o.sweep}); range {works.min():.3f} to {works.max():.3f} J')
    if o.out:
        json.dump(dict(cda=cda, t_perigee=t_perigee, thrust=A, start=s, length=l, middle=s + l / 2, impulse=A * l / 2,
                       impulse_integrated=y[8], work=y[6] + y[7], work_burn=y[7], work_air=y[6], v_eff=v_eff,
                       v_circ=v_circ, mu_energy=mu[0], mu_thrust=mu[1], stationarity=stationarity,
                       t_fastest=t_fastest, slsqp=dict(iterates=res.nit, message=res.message, thrust=Amax * xs[0],
                       start=T * xs[1], length=T * xs[2], impulse=Amax * xs[0] * T * xs[2] / 2),
                       sweep_starts=starts.tolist(), sweep_works=works.tolist(),
                       sweep_peak_start=s_peak, nadir=o.nadir, I_s=I_s, E_s=E_s), open(o.out, 'w'), indent=1)


if __name__ == '__main__':
    main()

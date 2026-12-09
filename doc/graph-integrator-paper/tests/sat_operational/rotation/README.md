# The order of the spacecraft's march under each law of a body's norm

The spacecraft's bodies are placed by Euler parameters q = (eta, eps) with the norm c = eta^2 + eps.eps - 1. Under
`norm_law = levels` the norm is a law at three levels (D^2 c, c and Dc, each with its own multiplier), and DIRK(4),
of stage order one, converges at order two on every work of the march. Under `norm_law = acceleration` (D^2 c alone)
the march converges at four per step, but c drifts, and the rotation, the angular velocity and the angular
acceleration, written for |q| = 1, then measure a rotation that is not the body's.

`norm_law = homogeneous` writes the rotation and the angular velocity as those of q / |q|, of degree zero in q:

    C^T e = e + 2 (eta eps x e + eps x (eps x e)) / n,       n = eta^2 + eps.eps
    omega = 2 (eta eps' - eta' eps - eps x eps') / n
    omega' = (2 (eta eps'' - eta'' eps - eps x eps'') - omega n') / n,   n' = 2 q.q'

The Lagrangian is then invariant under q -> s(t) q, so q.(the Euler-Lagrange rows) = 0 for every q: |q| is a gauge.
D^2 c alone fixes it, its multiplier is zero, and the drift of c reaches no law. Every law that reads a body's
orientation (the frame moment, the gravity gradient, the axes of the airspeed, the trim's angular acceleration, the
placement of the lumped tier) reads it through these formulas. `levels` remains the default and is bitwise unchanged.

## The runs

`rotation_runs.sh STAGE` on the binary `PROGRAM`, Newton's tolerance `TOL`, the burn-aligned DIRK(4) windows of C.8
with the counts (60, 80, 79, 80, 60) times 2^j, j = 0..4; `rotation_collect.py kind:law[:tol]` writes
`orders_<kind>_<law>[_tol<T>].csv`. Binary: `sat_operational_full_logs/bin/satellite_dynamics_homogeneous`, md5
4193b235f7ad9aab0fcd3e3a8f42c21f, built from the source of commit 684843b.

## Newton's tolerance

The balanced stop |F| <= tol (|F_0| + || |J| |x| + |rhs| ||) sums the orbit's rows and the attitude's rows in one
norm. The orbit's terms are of the order of m g |r|, the attitude's of J omega^2, many orders smaller, so at
tol = 1e-14 the attitude's rows end unresolved, and the homogeneous march's works at j = 3 move with the tolerance:

| tol | drag work at j = 3 (J) | largest norm multiplier |
|---|---|---|
| 1e-13 | -7795.905394 | 7.3e-6 |
| 1e-14 | -7796.118668 | 7.3e-6 |
| 1e-15 | -7796.086928 | 2.1e-8 |
| 1e-16 | -7796.094185 | 2.0e-9 |
| 1e-18 | -7796.093360050 | 2.2e-11 |
| 1e-20 | -7796.093360510 | 2.8e-14 |
| 1e-22 | -7796.093360513 | |

Below the rounding of the residual Newton ends at its floor (operation_newton's stop at rounding), the attitude's
rows resolved to their own digits, at no added cost (329 s at j = 4 against 330 s under `levels`). This is where
measuring the attitude's rows on the scale of the orbit's, a length through the radius of gyration, would let a
balanced tolerance resolve both. The order does not need it.

## Gate 1: the coast without the wheels (one rigid body, no joint), tol = 1e-20

Drag work, its change from the count before and the observed order:

| j | levels (J) | order | homogeneous (J) | order | largest abs(abs(q)^2 - 1) |
|---|---|---|---|---|---|
| 0 | -7796.093919130 | | -7795.954231232 | | 7.0e-8 |
| 1 | -7796.119860647 | | -7796.084398290 | | 4.3e-9 |
| 2 | -7796.101762829 | 0.52 | -7796.092864600 | 3.94 | 2.7e-10 |
| 3 | -7796.095559251 | 1.54 | -7796.093360510 | 4.09 | 1.7e-11 |
| 4 | -7796.093908002 | 1.91 | -7796.093392102 | 3.97 | 1.1e-12 |

The norm multiplier under `levels` is 4.06e-3 at every count. Under `homogeneous` it is 1e-14, at rounding.

## Gate 2: the coast with the reaction wheels (four bodies, three revolute joints at their three levels), tol = 1e-20

| observable | levels: orders | homogeneous: orders |
|---|---|---|
| W_nc | 0.40, 1.54, 1.91 | 3.92, 4.11, 3.97 |
| the torquers' work, int M_C . omega dt | 2.00, 2.00, 2.00 | 4.22, 3.86, 4.12 |
| E(T) | 5.01, 5.08, 6.03 | 5.00, 5.00, 4.88 |

The wheels' joints, stated at three levels, do not cap the order of these works: the norm was the only law that did. The energy's
closure E(T) - E(0) - W at j = 4 is -1.2e-5 J under `levels` and -6.9e-4 J under `homogeneous`. With each work's
remaining error extrapolated, both limits lie between -6e-4 and -8e-4 J, 5e-14 of |E| = 1.7e10 J.

## Cost

Equal. The rigid coast takes 22.3, 43.0, 84.0, 171.0 and 329.1 s under `homogeneous` against 23.0, 41.9, 82.6,
160.8 and 329.9 s under `levels`, at j = 0..4.

## The baseline burn with the wheels, tol = 1e-20

| work | levels: j = 4 (J) | orders | homogeneous: j = 4 (J) | orders |
|---|---|---|---|---|
| W_nc | -21.823720394 | -0.12, 1.57, 1.91 | -21.823177939 | 3.92, 4.11, 3.97 |
| the thrust's work | 7777.902222741 | 2.15, 2.04, 2.01 | 7777.902248489 | 4.01, 4.01, 4.00 |
| the drag's work | -7799.725943135 | 0.40, 1.54, 1.91 | -7799.725426428 | 3.92, 4.11, 3.97 |

The error of W_nc against the homogeneous march's Richardson limit, -21.823180 J:

| j | steps | levels (J) | homogeneous (J) |
|---|---|---|---|
| 0 | 359 | 1.0e-2 | 1.4e-1 |
| 1 | 718 | 2.8e-2 | 9.0e-3 |
| 2 | 1436 | 8.8e-3 | 5.2e-4 |
| 3 | 2872 | 2.3e-3 | 3.3e-5 |
| 4 | 5744 | 5.4e-4 | 2.1e-6 |

At the counts of D the homogeneous march is the less accurate one, by its larger leading constant. From j = 1 on it
is the more accurate, and at j = 2 it reaches the error of `levels` at j = 4 with a quarter of the steps.

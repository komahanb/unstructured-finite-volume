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

W_rest below is the log's work of the rest of the supply, the drag, the torquers and the motors together.

The balanced stop |F| <= tol (|F_0| + || |J| |x| + |rhs| ||) measures every row against one scale, and the scale
holds the orbit's terms, |x| about 6.7e6 m in the position. At tol = 1e-14 the attitude's rows end unresolved, and
the homogeneous march's works at j = 3 move with the tolerance:

| tol | W_rest at j = 3 (J) | largest norm multiplier |
|---|---|---|
| 1e-13 | -7795.905394 | 7.3e-6 |
| 1e-14 | -7796.118668 | 7.3e-6 |
| 1e-15 | -7796.086928 | 2.1e-8 |
| 1e-16 | -7796.094185 | 2.0e-9 |
| 1e-18 | -7796.093360050 | 2.2e-11 |
| 1e-20 | -7796.093360510 | 2.8e-14 |
| 1e-22 | -7796.093360513 | |

Below the rounding of the residual Newton ends at its floor (operation_newton's stop at rounding), the attitude's
rows resolved to their own digits, at no added cost (329 s at j = 4 against 330 s under `levels`). A balanced stop
that measures the attitude's rows on their own scale would make the tiny tolerance unnecessary. It is not tested
here. The body's kinematic rows already carry the weight 4 tr(J) / 3, of the form m k^2, and that does not close a gap
set by the orbit's 6.7e6 m.

## Gate 1: the coast without the wheels (one rigid body, no joint), tol = 1e-20

W_rest and the observed order:

| j | levels (J) | order | homogeneous (J) | order | largest abs(abs(q)^2 - 1) |
|---|---|---|---|---|---|
| 0 | -7796.093919130 | | -7795.954231232 | | 7.0e-8 |
| 1 | -7796.119860647 | | -7796.084398290 | | 4.3e-9 |
| 2 | -7796.101762829 | 0.52 | -7796.092864600 | 3.94 | 2.7e-10 |
| 3 | -7796.095559251 | 1.54 | -7796.093360510 | 4.09 | 1.7e-11 |
| 4 | -7796.093908002 | 1.91 | -7796.093392102 | 3.97 | 1.1e-12 |

The norm multiplier under `levels` is 4.06e-3 at every count. Under `homogeneous` it is 1e-14, at rounding.

## Gate 2: the coast with the reaction wheels as the paper states them, tol = 1e-20

`bodies = one`: one rigid body, each wheel's mass and moments among the spacecraft's and each wheel's angular
momentum, known from its motor's pulse, a load on it. No joint enters the march.

| observable | levels: orders | homogeneous: orders |
|---|---|---|
| W_nc | 0.40, 1.54, 1.91 | 3.92, 4.11, 3.97 |
| the torquers' work, int M_C . omega dt | 2.00, 2.00, 2.00 | 4.22, 3.86, 4.12 |
| E(T) | 5.01, 5.08, 6.03 | 5.00, 5.00, 4.88 |

The norm was the only law of this march that capped the order. The energy's
closure E(T) - E(0) - W at j = 4 is -1.2e-5 J under `levels` and -6.9e-4 J under `homogeneous`. With each work's
remaining error extrapolated, both limits lie between -6e-4 and -8e-4 J, 5e-14 of |E| = 1.7e10 J.

## Cost

Equal. The rigid coast takes 22.3, 43.0, 84.0, 171.0 and 329.1 s under `homogeneous` against 23.0, 41.9, 82.6,
160.8 and 329.9 s under `levels`, at j = 0..4.

## Gate 3: the coast with each wheel a rigid body on a revolute joint to the bus, tol = 1e-20

`bodies = parts`: four bodies, three revolute joints, each joint's conditions at their three levels.

| observable | levels: orders | homogeneous: orders |
|---|---|---|
| W_nc | 0.36, 1.54, 1.92 | 3.95, 4.23, 4.48 |
| the torquers' work, int M_C . omega dt | 2.00, 2.00, 2.00 | 2.47, 2.11, 2.09 |
| the bus's largest abs(abs(q)^2 - 1) | 1e-13 (kept by c) | 2.0e-6, 5.1e-7, 1.3e-7, 3.3e-8, 7.9e-9 |

W_nc keeps order four. The torquers' work, which reads the wheels' reaction on the bus, falls to order two, and the
bus's gauge drifts at order two: the joints' conditions at three levels reduce the order as the norm's did, and the
homogeneous chart removes only the norm's. A wheel placed on the bus by its spin angle about its axis, with no joint
conditions, would remove the joints'. The jointed march costs about nine times the march of `bodies = one` (2756 s
against 356 s at j = 4).

## The baseline burn with the wheels as the paper states them (bodies = one), tol = 1e-20

| work | levels: j = 4 (J) | orders | homogeneous: j = 4 (J) | orders |
|---|---|---|---|---|
| W_nc | -21.823720394 | -0.12, 1.57, 1.91 | -21.823177939 | 3.92, 4.11, 3.97 |
| the thrust's work | 7777.902222741 | 2.15, 2.04, 2.01 | 7777.902248489 | 4.01, 4.01, 4.00 |
| W_rest | -7799.725943135 | 0.40, 1.54, 1.91 | -7799.725426428 | 3.92, 4.11, 3.97 |

The adjoint's derivatives of W_nc (the log's reverse sweep, `work_reverse`) at j = 4 and their orders:

| derivative | levels: j = 4 | orders | homogeneous: j = 4 | orders |
|---|---|---|---|---|
| dW/dF (J/N) | 1555584.039201 | 2.15, 2.04, 2.01 | 1555584.044350 | 4.01, 3.98, 4.01 |
| dW/dt_s (J/s) | 0.07492588616 | 3.16, 4.19, 8.46 | 0.07492583261 | 3.71, 3.85, 5.92 |
| dW/dL (J/s) | 19.64829847567 | 3.17, 4.06, 5.61 | 19.64829850446 | 3.71, 3.85, 5.92 |

The two laws agree at j = 4 to 3e-9 (dW/dF), 7e-7 (dW/dt_s) and 1.5e-9 (dW/dL) relative.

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

## The baseline burn under BDF(k), tol = 1e-20 (stages bdf3, bdf4)

The same windows and counts, each window by BDF(k), whose first steps the chain takes by DIRK(4) until it has the
instants the family reads. Under `levels` the norm stays an algebraic condition, |q|^2 - 1 held to rounding, and
under `homogeneous` |q| is a gauge that drifts at the order of the march.

| march, law | W_nc at j = 4 (J) | orders | error at j = 0..4 against -21.823180 J | \|q\|^2 - 1 at j = 4 | seconds at j = 4 |
|---|---|---|---|---|---|
| BDF(3), levels | -21.787144068 | 2.92, 2.97, 2.98 | 1.3e2, 1.8e1, 2.3, 2.9e-1, 3.6e-2 | 1.2e-15 | 137 |
| BDF(3), homogeneous | -21.787184174 | 2.92, 2.97, 2.98 | 1.4e2, 1.8e1, 2.3, 2.9e-1, 3.6e-2 | 1.3e-8 | 129 |
| BDF(4), levels | -21.823072554 | 4.00, 4.01, 4.02 | 4.1, 2.6e-1, 1.6e-2, 1.0e-3, 1.1e-4 | 1.3e-15 | 153 |
| BDF(4), homogeneous | -21.823116256 | 3.99, 4.00, 4.00 | 4.1, 2.6e-1, 1.6e-2, 1.0e-3, 6.4e-5 | 2.7e-11 | 136 |

A multistep family states every law at the ends of its steps, where its values carry its order, so that BDF(k)
keeps order k with the norm in algebraic form, whereas DIRK(4), whose stages carry stage order one, falls to two
under `levels`. A BDF step costs about 40 per cent of a DIRK(4) step. The Richardson limit of BDF(4) under `levels`
is -21.823134 J, 4.6e-5 J from that of the homogeneous marches, a difference not traced.

## Every family the library states, j = 1, tol = 1e-20 (stage families)

The program offers every family the library names (`FAMILY_NAMES`), the library alone refusing an order it has no
rows for. Binary: `ufvm-time-partial/physics/satellite-dynamics/satellite_dynamics`, built from the source of the
commit that removed the program's own lists. Its BDF(4) run at j = 0 under `levels` gives W_nc = -17.72021877252437
J, the digits of `bdf4_burn_levels_j0`.

| family | levels: W_nc (J) | homogeneous: W_nc (J) |
|---|---|---|
| Adams-Moulton 2 | -77.334652603 | -77.294561524 |
| Adams-Moulton 3 | singular pivot in the first block | -18.784837104 |
| Adams-Moulton 4 | singular pivot in the first block | -21.788953540 |
| bdf_blend 2 | -132.036467230 | -131.953803463 |
| bdf_blend 4 | -21.740236912 | -21.736929806 |
| BDF(4), for comparison | -21.566497428 | -21.563974306 |
| DIRK(4), for comparison | -21.851463961 | -21.814204153 |

The sigma of Adams-Moulton has a root of modulus 1.72 at order three and 2.37 at order four, so that a component
fixed through the weighted derivatives grows by that factor a step. Under `levels` the norm's multipliers are such
components and the first block is singular, whereas the homogeneous chart has no such law and both orders march.

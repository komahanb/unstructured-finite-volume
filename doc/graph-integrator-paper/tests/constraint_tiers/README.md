# The tiers of a condition, stacked: where the order goes

The program `physics/constraint_tiers/constraint_tiers.f90` marches the pendulum of unit length and mass in Cartesian
coordinates, in the first-order form of `multibody_dynamics`:

    q' - v + G mu     = 0      kinematics (degree 1 in q)
    v' - a + G nu     = 0      rates      (degree 1 in v)
    a + g e_y + G lam = 0      motion     (degree 0 in a)

with G = q and the condition c = (|q|^2 - 1) / 2 at three tiers:

    tier 0:  c = 0                     reads q
    tier 1:  Dc = G . v = 0            reads v
    tier 2:  D^2 c = |v|^2 + q . a = 0 reads a

The highest tier stated pairs with lam in the motion. Each lower tier stated with it pairs with its own multiplier in
the row one degree above the tier: tier 0 with mu in the kinematics, tier 1 with nu in the rates. This is the
structure of `norm_law = levels` and of the joints. A tier stated alone pairs with lam.

The gap g of a tier is the degree of the row its multiplier acts in, less the degree of the state the tier reads:

| tiers | the gaps | index |
|---|---|---|
| 2 | 0 | 1 |
| 1 | 1 | 2 |
| 0 | 2 | 3 |
| 01, 02, 12, 012 | 1 for each lower tier, 0 for tier 2 | 2 |

Released at rest from 1 rad, g = 1, T = 3, N = 30 2^k + 1 instants. Errors at T against the angle's solution
(`reference.py`, DOP853 at 2.3e-14). Newton's tolerance 1e-20, each block started from its history (continued).
`tiers_study.py` writes `tiers_runs.csv` and `tiers_orders.csv`. `graded_start.py` writes `graded_start_M16.csv`.
`tableaux.py` builds the two tableaux of stage order two. The binary was compiled in the worktree against its
library at fcafbf5 (src unchanged since).

## Observed orders of the position at the three finest pairs

| tiers | DIRK(2) | DIRK(3) | DIRK(4) | BDF(2) | BDF(3) | BDF(4) | BDF(5) | BDF(6), start refined |
|---|---|---|---|---|---|---|---|---|
| 2 | 2.00 | 3.00 | 4.0 | 2.0 | 3.00 | 4.2 | 5.0 | 5.9 to 7.2 |
| 1 | 2.00 | 2.01 | 2.01 | 2.0 | 3.00 | 4.1 | 5.0 | |
| 0 | 1.00 | 1.00 | 1.00 | 2.0 | 3.00 | 4.0 | 4.9 | 6.6 to 5.9 |
| 01 | 2.00 | 2.01 | 2.00 | 2.0 | 3.00 | 4.0 | 5.0 | |
| 02 | 2.00 | 1.99 | 1.99 | 2.0 | 2.99 | 4.0 | 5.0 | |
| 12 | 2.00 | 2.01 | 2.01 | 2.0 | 3.00 | 4.1 | 5.0 | |
| 012 | 2.00 | 2.01 | 2.00 | 2.0 | 3.00 | 4.0 | 5.0 | 6.6, 6.5, 6.3, 6.1 |

The library's DIRK tableaux are stiffly accurate of stage order one. BDF(k) on uniform steps starts on DIRK(4), whose
local error h^5 caps BDF(6) at five (`tiers_orders.csv`). With the first step h/16 grown by 1.15 to h, BDF(6) keeps
six on every set of tiers.

## The tension lam and the stacked multipliers

| tiers | DIRK(p): order of lam | the role of lam |
|---|---|---|
| 2 | p | the multiplier of a tier of gap 0 |
| 1, 01 | 1 | the multiplier of a tier of gap 1 |
| 0 | 0, no convergence | the multiplier of a tier of gap 2 |
| 02, 12, 012 | 2 | gap 0, carried by a state of order 2 |

Under DIRK(4) on 012 the largest mu and nu halve with h (3.8e-2 at h = 0.1 to 6.0e-4 at h/64), order one. Under
BDF(4) they fall by eight, order three. Under BDF(k) lam converges at order k on every set of tiers until a floor.
On tier 0 alone that floor is near 2e-10, where rounding divided by h^2 takes over (BDF(4): 1.9e-4 to 1.6e-9 at
orders 4.4, 4.3, 4.2, 4.1, then 2.3e-10 and 2.4e-9).

## The pattern

A stage of a Runge-Kutta step is accurate to h^(q+1), q its stage order, against h^(p+1) at the step's end. A law
stated at the stages forces those stage values onto it. Its multiplier takes up the stage error, and it acts g
derivatives above the state the law reads, so it takes it up divided by h^g. Then:

    state:                      p             at g = 0
                                min(p, q + 1) at g = 1
                                min(p, q)     at g = 2
    multiplier of a tier of gap g:  q + 1 - g

measured here with q = 1: 2, 1 for the state and 1, 0 for the multiplier at g = 1, 2 under every p. A stack in the
`levels` form gives every lower tier the gap one, so the order falls to q + 1 = 2. A lower tier alone with its
multiplier in the motion has the gap two and falls to q = 1. The order a scheme keeps depends on its stage order,
not on its classical order: a sixth-order DIRK of stage order one falls to 2 on a stack. A multistep BDF has no
stages. It states every law at the step's end, where its values carry its own order, so it keeps k on every set of
tiers, including the index three.

Each tier holds the order alone only where it determines what it reads, the gap zero: tier 2 alone. Tier 0 or tier 1
alone, with its multiplier in the motion, loses order as a stack does.

Initial data are the lower tiers stated at one instant: tier 2 alone with c = 0 and Dc = 0 at t = 0. There they
inject no error, and c drifts at the scheme's order (DIRK(4): 1.5e-8 at h = 0.1 to 7.6e-14 at h/32, order four,
DIRK(2): order two). Where a lower tier is stated is a choice: at the first instant (order p, c drifts at order p),
at each step's end (order p, c exact there, the projection measured at order four on 2026-10-16, design B, removed
since), or at every stage (order min(p, q + 1)).

## The tableaux of stage order two

TR-BDF2, ESDIRK3 and ESDIRK4 (`tableaux.py`: stiffly accurate, an explicit first stage, stage order two, R(inf) = 0)
march tier 2 alone at their orders, 2.00, 3.00 and 4.0. With any lower tier the Newton matrix is singular: at the
explicit first stage the state is fixed by the step's start, a law that reads only state has nothing to determine,
and its multiplier there has no row (the 126 failures of `tiers_runs.csv`). Stage order two cannot carry a tier of
degree zero in the state without an implicit first stage, and an implicit first stage caps the stage order at one.
The prediction for a tableau that could, min(p, 3) on a stack and min(p, 2) on tier 0 alone, is untested here.

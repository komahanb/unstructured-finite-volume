"""Stiffly accurate ESDIRK tableaux of stage order two, for constraint_tiers.f90.

tableaux.py prints each tableau as a Fortran array, its order conditions' defects, its stage order and its stability at
infinity R(inf) = 1 - b^T A^-1 1 computed on the implicit part (the explicit first stage repeats the step's start).
"""
import numpy as np
from math import sqrt


def check(name, A, p_claim):
    A = np.array(A, float)
    b, c = A[-1], A.sum(1)
    one = np.ones(len(c))
    cond = {'b.1 - 1': b @ one - 1, 'b.c - 1/2': b @ c - 1 / 2, 'b.c2 - 1/3': b @ c**2 - 1 / 3,
            'b.Ac - 1/6': b @ A @ c - 1 / 6}
    if p_claim >= 4:
        cond.update({'b.c3 - 1/4': b @ c**3 - 1 / 4, 'b.cAc - 1/8': b @ (c * (A @ c)) - 1 / 8,
                     'b.Ac2 - 1/12': b @ A @ c**2 - 1 / 12, 'b.AAc - 1/24': b @ A @ A @ c - 1 / 24})
    stage2 = np.abs(A @ c - c**2 / 2).max()
    stage3 = np.abs(A @ c**2 - c**3 / 3).max()
    # stability at infinity: the implicit stages 2..s, the first stage the start y0
    Ai = A[1:, 1:]
    a1 = A[1:, 0]
    # stages Y = y0 + z A Y' with y' = lambda y, z -> inf: R(inf) = 1 - b_i^T Ai^-1 (1 - ... ) evaluated numerically
    z = 1e12
    s = len(c)
    M = np.eye(s) - z * A
    R = 1 + z * b @ np.linalg.solve(M, one)
    print(f'{name}: c = {np.round(c, 6)}  stage-order defects C(2) {stage2:.1e} C(3) {stage3:.1e}  R(inf) {R:.3f}')
    for k, v in cond.items():
        print(f'    {k:14s} {v: .1e}')
    rows = ', '.join(f'{x:.17f}_dp' for x in A.T.ravel())
    print(f'    reshape([{rows}], [{s}, {s}])')


g = 2 - sqrt(2)
d, w = g / 2, sqrt(2) / 4
check('trbdf2 (order 2, stage order 2)', [[0, 0, 0], [d, d, 0], [w, w, d]], 2)

# ESDIRK3: four stages, gamma of L-stability, c3 = 3/5
g = 0.43586652150845899942
c2, c3 = 2 * g, 0.6
a32 = (c3**2 / 2 - g * c3) / c2
a31 = c3 - g - a32
M = np.array([[1, 1, 1], [0, c2, c3], [0, c2**2, c3**2]])
a41, a42, a43 = np.linalg.solve(M, [1 - g, 1 / 2 - g, 1 / 3 - g])
check('esdirk3 (order 3, stage order 2)', [[0, 0, 0, 0], [g, g, 0, 0], [a31, a32, g, 0], [a41, a42, a43, g]], 3)

# ESDIRK4: six stages, gamma = 1/4, c = 0, 1/2, c3, c4, c5, 1; rows 3..5 by stage order two with free entries chosen
# so that R(inf) is small; the last row by the five order conditions left under stage order two
from scipy.optimize import least_squares


def esdirk4(x):
    g, c3, c4, c5, f4, f5a, f5b = x
    c = np.array([0, 2 * g, c3, c4, c5, 1.0])
    A = np.zeros((6, 6))
    A[1, :2] = g
    for i in range(2, 6):
        A[i, i] = g
    def row(i, free):
        # unknowns a_i0..a_i,i-1, the first len(free) of a_i2.. given, solve a_i0 and a_i1 from the two conditions
        given = np.zeros(i)
        given[2:2 + len(free)] = free
        r1 = c[i] - g - given.sum()
        r2 = c[i]**2 / 2 - g * c[i] - given @ c[:i]
        # a_i0 + a_i1 = r1, a_i1 c1 = r2
        a1 = r2 / c[1]
        given[0], given[1] = r1 - a1, a1
        return given
    A[2, :2] = row(2, [])
    A[3, :3] = row(3, [f4])
    A[4, :4] = row(4, [f5a, f5b])
    # last row: b_0..b_4 with b_5 = g
    Aq = A @ c**2
    M = np.array([np.ones(5), c[:5], c[:5]**2, c[:5]**3, Aq[:5]])
    # the last stage is the last row, so its (A c^2) is b.c^2 = 1/3
    rhs = np.array([1 - g, 1 / 2 - g, 1 / 3 - g, 1 / 4 - g, 1 / 12 - g / 3])
    A[5, :5] = np.linalg.solve(M, rhs)
    return A


def defect(x):
    A = esdirk4(x)
    one = np.ones(6)
    z = 1e8
    R = 1 + z * A[-1] @ np.linalg.solve(np.eye(6) - z * A, one)
    return [R, 0.05 * np.abs(A).max() / 10]


x0 = [0.25, 0.83, 0.5, 0.75, 0.1, 0.1, 0.1]
fixed = least_squares(lambda y: defect([0.25, 0.83, *y]), x0[2:], xtol=1e-15, ftol=1e-15)
A4 = esdirk4([0.25, 0.83, *fixed.x])
check('esdirk4 (order 4, stage order 2)', A4, 4)

"""Independent reference for CasADi's Van der Pol optimal-control example (direct_single_shooting.py):
x1' = (1 - x2^2) x1 - x2 + u, x2' = x1 (x2 = q, x1 = q_t), x(0) = (0, 1), T = 10, N = 20 piecewise-constant u,
J = int (x1^2 + x2^2 + u^2) dt, -1 <= u <= 1; optional path constraint x1(t_k) >= -0.25 at the interval ends.
Fixed-step RK4 with M steps per interval and forward sensitivities, so J and dJ/du are exact for the discretization."""
import sys, numpy as np
from scipy.optimize import minimize
T, N = 10.0, 20
def simulate(u, M):
    h = T / N / M; x = np.array([0.0, 1.0]); S = np.zeros((2, N)); J = 0.0; dJ = np.zeros(N); ends = []; dends = []
    def f(x, uk): return np.array([(1 - x[1]**2) * x[0] - x[1] + uk, x[0]])
    def fx(x): return np.array([[1 - x[1]**2, -2 * x[0] * x[1] - 1], [1.0, 0.0]])
    def L(x, uk): return x[0]**2 + x[1]**2 + uk**2
    for k in range(N):
        e = np.zeros(N); e[k] = 1.0
        for _ in range(M):
            # RK4 on the state, the sensitivities S (2 x N) and the quadrature
            def F(x, S):
                return f(x, u[k]), fx(x) @ S + np.outer([1.0, 0.0], e), L(x, u[k]), 2 * x @ S + 2 * u[k] * e
            k1 = F(x, S); k2 = F(x + h/2*k1[0], S + h/2*k1[1]); k3 = F(x + h/2*k2[0], S + h/2*k2[1]); k4 = F(x + h*k3[0], S + h*k3[1])
            J += h/6*(k1[2] + 2*k2[2] + 2*k3[2] + k4[2]); dJ += h/6*(k1[3] + 2*k2[3] + 2*k3[3] + k4[3])
            x = x + h/6*(k1[0] + 2*k2[0] + 2*k3[0] + k4[0]); S = S + h/6*(k1[1] + 2*k2[1] + 2*k3[1] + k4[1])
        ends.append(x[0]); dends.append(S[0].copy())
    return J, dJ, np.array(ends), np.array(dends)
def solve(M, path):
    cons = [] if not path else [{'type': 'ineq', 'fun': lambda u: simulate(u, M)[2] + 0.25, 'jac': lambda u: simulate(u, M)[3]}]
    r = minimize(lambda u: simulate(u, M)[:2], np.zeros(N), jac=True, method='SLSQP', bounds=[(-1, 1)] * N,
                 constraints=cons, options={'ftol': 1e-14, 'maxiter': 500})
    return r
if __name__ == '__main__':
    for path in (False, True):
        for M in (4, 40):
            r = solve(M, path)
            print(f"path={path!s:5} M={M:3d}: J* = {r.fun:.10f}, iterations {r.nit}, success {r.success}")
            print('   u* =', ' '.join(f"{v:+.5f}" for v in r.x))

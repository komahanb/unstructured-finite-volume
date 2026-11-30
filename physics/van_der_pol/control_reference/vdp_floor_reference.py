"""Independent reference for the floored control as van_der_pol_studies states it (velocity_floor_law = at_least):
the smooth maximum of f = floor - q_t over the march, KS = (1/w) log((1/T) int_0^T exp(w f) dt), at most zero,
beside -1 <= w_k <= 1, on CasADi's benchmark (N = 20, T = 10, x(0) = (0, 1), J = int x1^2 + x2^2 + u^2).
Fixed-step RK4, M steps an interval, forward sensitivities; the integral of exp(w f) by Simpson's rule on the
RK4 grid with the midpoints taken from the RK4 stage 2/3 average (Hermite would do as well; M is large).
CasADi itself bounds x1 at the 20 edges alone, so this is not CasADi's number."""
import sys, numpy as np
from scipy.optimize import minimize
T, N = 10.0, 20
def run(u, M, floor=-0.25, weight=100.0):
    h = T / N / M; x = np.array([0.0, 1.0]); S = np.zeros((2, N)); J = 0.0; dJ = np.zeros(N)
    f = lambda x, uk: np.array([(1 - x[1]**2) * x[0] - x[1] + uk, x[0]])
    fx = lambda x: np.array([[1 - x[1]**2, -2 * x[0] * x[1] - 1], [1.0, 0.0]])
    xs = [x.copy()]; Ss = [S[0].copy()]
    for k in range(N):
        e = np.zeros(N); e[k] = 1.0
        def F(x, S):
            return f(x, u[k]), fx(x) @ S + np.outer([1.0, 0.0], e), x[0]**2 + x[1]**2 + u[k]**2, 2 * x @ S + 2 * u[k] * e
        for _ in range(M):
            k1 = F(x, S); k2 = F(x + h/2*k1[0], S + h/2*k1[1]); k3 = F(x + h/2*k2[0], S + h/2*k2[1]); k4 = F(x + h*k3[0], S + h*k3[1])
            J += h/6*(k1[2] + 2*k2[2] + 2*k3[2] + k4[2]); dJ += h/6*(k1[3] + 2*k2[3] + 2*k3[3] + k4[3])
            x = x + h/6*(k1[0] + 2*k2[0] + 2*k3[0] + k4[0]); S = S + h/6*(k1[1] + 2*k2[1] + 2*k3[1] + k4[1])
            xs.append(x.copy()); Ss.append(S[0].copy())
    v = np.array([p[0] for p in xs]); dv = np.array(Ss)            # q_t = x1 and its sensitivities at the grid
    g = np.exp(weight * (floor - v)); dg = -weight * g[:, None] * dv
    wts = np.ones(len(v)); wts[1:-1:2] = 4; wts[2:-1:2] = 2; wts *= h / 3   # Simpson (even number of steps)
    mean = wts @ g / T; dmean = wts @ dg / T
    ks = np.log(mean) / weight; dks = dmean / (mean * weight)
    return J, dJ, ks, dks, v.min()
if __name__ == '__main__':
    M = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    u0 = np.load('u_star.npy') if len(sys.argv) > 2 else np.zeros(N)
    cons = [{'type': 'ineq', 'fun': lambda u: -run(u, M)[2], 'jac': lambda u: -run(u, M)[3]}]
    r = minimize(lambda u: run(u, M)[:2], u0, jac=True, method='SLSQP', bounds=[(-1, 1)] * N, constraints=cons,
                 options={'ftol': 1e-13, 'maxiter': 500})
    J, _, ks, _, vmin = run(r.x, M)
    print(f"M={M}: J* = {J:.10f}, KS = {ks:.3e}, least q_t on the grid {vmin:.5f}, success {r.success} ({r.message}), it {r.nit}")
    print('   u* =', ' '.join(f"{v:+.5f}" for v in r.x))

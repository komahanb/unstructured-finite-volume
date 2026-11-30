"""Fully stressed thickness strips of a rotating bar (centrifugal axial stress only).
sigma at the inner edge of strip k = (rho w^2 / 2) [ a_k + sum_{j>k} (t_j/t_k) a_j ],  a_k = r_k^2 - r_{k-1}^2.
Min mass under sigma_k <= b * yield and t_k >= tmin: from the tip inward, t_k = max(tmin, W_k / (s - a_k))."""
import sys, json
rho, w, sy, r0, R, chord = 2500.0, 109.12, 350e6, 0.44, 2.0, 0.121
def design(b, N, tmin=0.01):
    s = b * sy * 2 / (rho * w * w)
    r = [r0 + (R - r0) * k / N for k in range(N + 1)]
    a = [r[k + 1] ** 2 - r[k] ** 2 for k in range(N)]
    t = [0.0] * N; W = 0.0
    for k in reversed(range(N)):
        t[k] = max(tmin, W / (s - a[k])); W += t[k] * a[k]
    return t
def mass_per_rev(t, N):   # kg s over one revolution, one blade: rho * chord * sum(t_k dr) * (2 pi / w)
    dr = (R - r0) / N
    return rho * chord * sum(x * dr for x in t) * 2 * 3.141592653589793 / w
if __name__ == '__main__':
    N = int(sys.argv[1]); b = float(sys.argv[2])
    for beff in (b, 1.02 * b):
        t = design(beff, N)
        print(f"b={beff:.4f}: root {t[0]*100:.4f} cm, strips above tmin {sum(x > 0.0100001 for x in t)}, "
              f"largest step {max(abs(t[i]-t[i+1]) for i in range(N-1))*1000:.3f} mm, mass/rev one blade {mass_per_rev(t,N):.5f} kg s, "
              f"uniform 1 cm {mass_per_rev([0.01]*N,N):.5f} kg s")
        print('  t (cm):', ' '.join(f"{x*100:.3f}" for x in t))

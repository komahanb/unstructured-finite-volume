"""Predict the KS-constrained optimum of the strip problem: min mass s.t. KS <= 1, where
KS = (1/w) log( (1/L) int exp(w I(x)) dx ), I = (sigma/(b sy))^2, sigma the centrifugal axial stress.
The fully stressed design at an effective bound b_eff is used as the family; b_eff is found with KS = 1."""
import sys, math
sys.path.insert(0, sys.argv[1]); from fully_stressed import design, mass_per_rev, rho, w, sy, r0, R
def ks_of(t, b, wks=100.0, n=400):
    N = len(t); L = R - r0; tot = 0.0; peak = 0.0
    edges = [r0 + L * k / N for k in range(N + 1)]
    load = [0.0] * (N + 1)                    # sum_{j>=k} t_j a_j
    for k in reversed(range(N)): load[k] = load[k + 1] + t[k] * (edges[k + 1] ** 2 - edges[k] ** 2)
    for k in range(N):
        for i in range(n):
            r = edges[k] + (edges[k + 1] - edges[k]) * (i + 0.5) / n
            sig = rho * w * w / 2 * ((edges[k + 1] ** 2 - r * r) + load[k + 1] / t[k])
            I = (sig / (b * sy)) ** 2; peak = max(peak, I)
            tot += math.exp(wks * (I - 1.0)) * (edges[k + 1] - edges[k]) / n
    return 1.0 + math.log(tot / L) / wks, peak
if __name__ == '__main__':
    N, b = int(sys.argv[2]), float(sys.argv[3])
    lo, hi = b, 1.2 * b
    for _ in range(60):
        mid = 0.5 * (lo + hi); ks, pk = ks_of(design(mid, N), b)
        (lo, hi) = (mid, hi) if ks < 1.0 else (lo, mid)
    t = design(lo, N); ks, pk = ks_of(t, b)
    print(f"b_eff/b = {lo/b:.4f}, KS = {ks:.6f}, peak index = {pk:.4f}, root = {t[0]*100:.4f} cm, strips above 1 cm = {sum(x>0.0100001 for x in t)}, mass 4 blades = {4*mass_per_rev(t,N):.5f} kg s")
    print('  t (cm):', ' '.join(f"{x*100:.3f}" for x in t))
    u = [0.02] * N; print(f"uniform 2 cm: KS = {ks_of(u, b)[0]:.4f}, peak = {ks_of(u, b)[1]:.4f}; uniform 1 cm mass 4 blades = {4*mass_per_rev([0.01]*N,N):.5f} kg s")

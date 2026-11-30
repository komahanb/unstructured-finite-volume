"""Compare van_der_pol_studies' control record with the SciPy references (RK4, M = 200 an interval)."""
import sys, json, numpy as np
case, path = sys.argv[1], sys.argv[2]
recs = [json.loads(l) for l in open(path)]
ctl = [r for r in recs if r.get('record') == 'control']
if not ctl: print(case, ': no control record; kinds', sorted({r.get('record') for r in recs})); sys.exit(1)
c = ctl[-1]
print(case, ': keys', sorted(c.keys()))
J = c['J']; w = np.array(c['w'], float)
grad0 = np.array([-1.95347369, -3.05930223, -2.93024148, -1.97940949, -0.87992844, +0.09525084, +1.24644106, +2.40952633,
                  +2.78741575, +2.11916626, +1.05343060, +0.25926541, -0.54311147, -1.64876348, -2.55691218, -2.50784152,
                  -1.60038735, -0.64659826, -0.12431133, +0.06668606])
ustar = np.array([0.0906132565, 0.8334500979, 1.0, 0.9234853424, 0.6466278725, 0.3747815690, 0.1696698756, 0.0415103398,
                  -0.0234587792, -0.0459588908, -0.0448732720, -0.0338732903, -0.0211761013, -0.0107222015, -0.0036896594,
                  0.0002031590, 0.0017925553, 0.0019503892, 0.0013579919, 0.0004678336])
ref = {'pinned_zero': 36.096822082364, 'pinned_optimum': 2.933006940266, 'benchmark_free': 2.933006940266,
       'benchmark_floor': 3.6221432838}[case]
print(f"   J = {J:.10f}   reference {ref:.10f}   relative {abs(J - ref) / ref:.2e}")
if 'gradient' in c:
    g = np.array(c['gradient'], float)
    gr = grad0 if case == 'pinned_zero' else None
    if gr is not None:
        print(f"   gradient against SciPy: largest |difference| {np.max(np.abs(g - gr)):.2e}, relative to the largest entry {np.max(np.abs(g - gr)) / np.max(np.abs(gr)):.2e}")
    else:
        print('   gradient at the optimum (only the pinned bound entry should be large):', ' '.join(f"{x:+.2e}" for x in g))
if case == 'benchmark_free':
    print(f"   w against u*: largest |difference| {np.max(np.abs(w - ustar)):.2e}; w3 = {w[2]:.10f}")
for k in ('ended', 'least_rate', 'mu_floor', 'intervals', 'law'):
    if k in c: print(f"   {k} = {c[k]}")

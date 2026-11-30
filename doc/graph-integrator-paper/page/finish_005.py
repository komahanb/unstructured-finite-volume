"""After the service's weighted chord run: its design, the stress-blind reference at the program's thickness,
the BEMT at the program's chords, the inequality of the costs, and the strings for the page."""
import sys, json, numpy as np
sys.path.insert(0, '/home/komahan/git/ufv-applications/physics/rotorcraft-dynamics/aero_reference')
import bemt_weighted as bw
from scipy.optimize import minimize
run = sys.argv[1]; out = sys.argv[2]
recs = [json.loads(l) for l in open(f'{run}/rotorcraft_dynamics.jsonl')]
f = [r for r in recs if r.get('record') == 'functions'][-1]; d = [r for r in recs if r.get('record') == 'design'][-1]
v = d['thickness']; t = np.array(v[:32]); c = np.array(v[32:64])
T_rev = 2 * np.pi / 109.12; rate = 0.005
J_prog = f['mass'] / T_rev + rate * f['power'][0]
mass = lambda cc: bw.rho_s * np.sum(cc * t) * bw.L
J = lambda cc: mass(cc) + rate * bw.aero(cc)[1]
c0 = np.full(32, 0.121); J0 = J(c0)
cons = [{'type': 'ineq', 'fun': lambda cc: bw.aero(cc)[0] / bw.T_req - 1.0},
        {'type': 'ineq', 'fun': lambda cc: 0.01 - np.diff(cc)}, {'type': 'ineq', 'fun': lambda cc: 0.01 + np.diff(cc)}]
res = minimize(lambda cc: J(cc) / J0, c0, method='SLSQP', bounds=[(0.04, 0.20)] * 32, constraints=cons, options={'ftol': 1e-15, 'maxiter': 2000})
Tb, Pb = bw.aero(c)
info = dict(ended=d.get('ended'), mu_ks=d.get('mu_ks'), mu_thrust=d.get('mu_thrust'), thrust=f['thrust'][0], power=f['power'][0],
            mass_kgs=f['mass'], ks=f['ks'], peak=f['peak'], J_prog=J_prog, J_ref=J(res.x), ref_success=bool(res.success),
            bemt_at_prog=[Tb, Pb], t_min=float(t.min()), t_max=float(t.max()), chord=c.tolist(), thickness=t.tolist(), ref_chord=res.x.tolist(),
            max_dc_outboard=float(np.max(np.abs(c[8:] - res.x[8:]))), max_dc=float(np.max(np.abs(c - res.x))))
json.dump(info, open(out, 'w'), indent=1)
print(f"ended {info['ended']}, mu_ks {info['mu_ks']}, mu_thrust {info['mu_thrust']}")
print(f"thrust {info['thrust']:.6f} N, power {info['power']:.4f} W, mass {info['mass_kgs']:.6f} kg s ({info['mass_kgs']/T_rev:.4f} kg), ks {info['ks']:.4f}, peak {info['peak']:.4f}")
print(f"thickness {100*info['t_min']:.3f} .. {100*info['t_max']:.3f} cm")
print(f"J/T_rev program {J_prog:.6f} kg; stress-blind reference at the program's thickness {info['J_ref']:.6f} kg (success {res.success}); difference {J_prog - info['J_ref']:+.6f} kg")
print(f"BEMT at the program's chords: thrust {Tb:.6f} N, power {Pb:.4f} W (program {info['thrust']:.6f}, {info['power']:.4f})")
print('chord program  :', ' '.join(f"{100*x:.2f}" for x in c))
print('chord reference:', ' '.join(f"{100*x:.2f}" for x in res.x))
print(f"largest chord difference: all strips {1000*info['max_dc']:.3f} mm, strips 9 to 32 {1000*info['max_dc_outboard']:.3f} mm")

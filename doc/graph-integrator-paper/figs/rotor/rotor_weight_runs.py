"""The stress-limited blade optimized again at other weights of the smooth maximum: for each run, how it ended, its
iterates and wall time, the objective, the multipliers, the program's smooth maximum and peak, and the failure index
re-evaluated at the nodes and at the root face from the stored coefficients. Writes its own file, apart from
rotor_post.json.
    python3 -I rotor_weight_runs.py <run> [<run> ...] weight_runs.json
A run directory holds rotorcraft_dynamics.jsonl and setup.txt, with the log as rotorcraft_dynamics.log (service
runs) or run.log (local runs), and the wall time in run.json or time.log."""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rotor_extract import records, design_of, stress, history   # noqa: E402
from rotor_weight import shares                                   # noqa: E402


def elapsed(run):
    if os.path.exists(os.path.join(run, 'run.json')):
        j = json.load(open(os.path.join(run, 'run.json')))
        return float(j['ended'] - j['started']), 'alone, on the service'
    return float(open(os.path.join(run, 'time.log')).read().split()[-1]), 'three runs at once on four cores'


def main():
    runs, out_path = sys.argv[1:-1], sys.argv[-1]
    out = []
    for run in runs:
        log = next(os.path.join(run, n) for n in ('rotorcraft_dynamics.log', 'run.log') if os.path.exists(os.path.join(run, n)))
        rec = records(run)
        setup, fun, des = rec['setup'][0], rec['functions'][0], rec['design'][0]
        rho = float(setup['ks_weight'])
        its, _, rev = history(log)
        h, c = design_of(rec)
        x, weight, fi, _, _ = stress(rec, h, c)
        face = float(stress(rec, h, c, at=np.array([0.0]))[2].max())
        tw = np.r_[0.5, np.ones(fi.shape[0] - 2), 0.5]
        wn = tw[:, None, None] * np.ones(fi.shape[1])[None, :, None] * weight[None, None, :]
        wn = wn / wn.sum()
        ks_r, induced, kl, _ = shares(fi, wn, rho)
        peak = float(fi.max())
        node = np.unravel_index(int(fi.argmax()), fi.shape)
        seconds, how = elapsed(run)
        shifts = [it.get('shift', 0.0) for it in its]
        row = dict(run=run, rho=rho, ended=des['ended'], iterates=len(its), met=rev['end'].get('met'),
                   stationarity=rev['end'].get('stationarity'), tolerance=rev['end'].get('tolerance'),
                   seconds=seconds, how=how, J=its[-1]['J'], mass=fun['mass'], power=fun['power'][0],
                   thrust=fun['thrust'][0], mu_ks=des['mu_ks'][0], mu_thrust=des['mu_thrust'][0],
                   ks=fun['ks'], peak_program=fun['peak'], peak=peak, peak_at=[int(v) for v in node],
                   peak_x=float(x[node[2]]), face=face, gap_rho=(fun['peak'] - fun['ks']) * rho,
                   ks_replica=float(ks_r), induced=induced, stress_pct=100.0 * (np.sqrt(peak) - 1.0),
                   face_pct=100.0 * (np.sqrt(face) - 1.0), shift_max=float(max(shifts)),
                   shift_last=[float(v) for v in shifts[-3:]], h=[float(v) for v in h], c=[float(v) for v in c])
        out.append(row)
        print(f'rho {rho:6.0f}: {row["ended"]}, {row["iterates"]} iterates, {seconds:.0f} s ({how}); J {row["J"]:.10f}, '
              f'mass {row["mass"]:.6f}, power {row["power"]:.3f} W, mu_ks {row["mu_ks"]:.4e}')
        print(f'           ks {row["ks"]:.12f}, peak {peak:.6f} (program {fun["peak"]:.6f}) at x {row["peak_x"] * 1e3:.3f} mm, '
              f'point {node[1]}, gap*rho {row["gap_rho"]:.3f}; root face {face:.6f}; stress +{row["stress_pct"]:.2f} %, '
              f'face +{row["face_pct"]:.2f} %; induced {induced:.6f}; largest shift {row["shift_max"]:.3g}')
        print(f'           h1..3 {np.round(h[:3] * 1e3, 4).tolist()} mm, c1..3 {np.round(c[:3] * 1e3, 3).tolist()} mm')
    json.dump(out, open(out_path, 'w'))
    print('written', out_path)


if __name__ == '__main__':
    main()

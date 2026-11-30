"""The smooth maximum of the failure index against its weight rho, on each stored blade, by the program's rule
(operation_field: m + log(mean of exp(rho (f - m))) / rho over the section points, the span's quadrature and the
instants). For each rho: the smooth maximum ks, the induced mean <f>_p = d(rho ks)/d rho (the index averaged with
the shares p of the exponentials), the derivative d ks / d rho = KL(p || w) / rho^2, and the gaps to the largest
nodal index. The instants' rule is chosen by matching the program's own ks at the run's weight.
    python3 -I rotor_weight.py rotor_post.json weight.json"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rotor_extract import records, design_of, stress   # noqa: E402

RHOS = [1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 1.0e4, 3.0e4, 1.0e5]


def shares(fi, wn, rho):
    """The normalized measure w, the shares p and the smooth maximum at rho, all on the flattened points."""
    f = fi.reshape(-1); w = wn.reshape(-1)
    m = f.max()
    e = w * np.exp(rho * (f - m))
    z = e.sum()
    p = e / z
    ks = m + np.log(z) / rho
    nz = p > 0
    kl = float((p[nz] * np.log(p[nz] / w[nz])).sum())
    return ks, float((p * f).sum()), kl, p


def main():
    post, out_path = sys.argv[1], sys.argv[2]
    P = json.load(open(post))
    sources, val = P['sources'], P['validation']
    out = dict(rhos=RHOS)
    for name in ('initial', 'power', 'physical'):
        rec = records(sources[name])
        setup = rec['setup'][0]
        h, c = design_of(rec)
        x, weight, fi, _, _ = stress(rec, h, c)                  # fi: instants x section points x nodes
        nt, ns, nn = fi.shape
        target = val[name]['target']['ks']
        rules = dict(uniform=np.ones(nt), trapezoid=np.r_[0.5, np.ones(nt - 2), 0.5], after_first=np.r_[0.0, np.ones(nt - 1)])
        fits = {}
        for rule, tw in rules.items():
            wn = tw[:, None, None] * np.ones(ns)[None, :, None] * weight[None, None, :]
            wn = wn / wn.sum()
            fits[rule] = (abs(shares(fi, wn, setup['ks_weight'])[0] - target), wn)
        rule = min(fits, key=lambda r: fits[r][0])
        wn = fits[rule][1]
        peak = float(fi.max())
        face = float(stress(rec, h, c, at=np.array([0.0]))[2].max())
        mean = float((wn * fi).sum())
        rows = []
        for rho in RHOS:
            ks, induced, kl, _ = shares(fi, wn, rho)
            d = 1e-4 * rho
            fd = (shares(fi, wn, rho + d)[0] - shares(fi, wn, rho - d)[0]) / (2 * d)
            rows.append(dict(rho=rho, ks=ks, induced=induced, dks=kl / rho ** 2, dks_fd=fd, gap_ks=peak - ks,
                             gap_induced=peak - induced))
        out[name] = dict(rule=rule, rule_misfits={r: fits[r][0] for r in fits}, peak=peak, face=face, mean=mean,
                         program_ks=target, program_weight=setup['ks_weight'], rows=rows,
                         h=[float(v) for v in h], c=[float(v) for v in c])
        print(f'{name}: instants {rule} (misfits ' + ', '.join(f'{r} {fits[r][0]:.1e}' for r in fits) + f'); '
              f'peak {peak:.6f}, root face {face:.6f}, mean {mean:.6f}')
        for r in rows:
            print(f'   rho {r["rho"]:8.0f}  ks {r["ks"]:.6f}  gap {r["gap_ks"]:.2e}  induced {r["induced"]:.6f} gap {r["gap_induced"]:.2e}'
                  f'  dks/drho {r["dks"]:.3e} (fd {r["dks_fd"]:.3e})')
        print(f'   h1..4 {np.round(h[:4] * 1e3, 3).tolist()} mm, c1..4 {np.round(c[:4] * 1e3, 2).tolist()} mm')
    json.dump(out, open(out_path, 'w'))
    print('written', out_path)


if __name__ == '__main__':
    main()

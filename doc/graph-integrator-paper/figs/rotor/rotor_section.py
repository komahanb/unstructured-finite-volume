"""The failure index over the whole section of each blade, at its first node and at the root face, by the program's own
law: the Green strain of the beam's placement, exactly as rotor_extract.stress evaluates it at the six points of the
section, here on a grid of the rectangle. The six points of the grid are checked against stress() before writing.
    python3 -I rotor_section.py rotor_post.json section.json"""
import json, os, sys
import numpy as np
from scipy.interpolate import BSpline
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rotor_extract import records, design_of, stress, SPAN, STRIPS, KNOTS, DEGREE, ACROSS, THROUGH   # noqa: E402

NY, NZ = 241, 49                       # grid points across the chord and through the thickness, ends included


def section(rec, h, c, x, i, yn, zn):
    """The index at the points (yn c, zn h) of the section at x along the span, instant i; yn, zn in [-1/2, 1/2]."""
    setup, field = rec['setup'][0], rec['field'][0]
    E, nu, Y, kb = setup['modulus'], setup['poisson'], setup['yield'], setup['ks_bound']
    G = E / (2.0 * (1.0 + nu))
    s = min(int(x / (SPAN / STRIPS)), STRIPS - 1)
    cs, hs = c[s], h[s]
    spl = {k: BSpline(KNOTS, np.array(field['points_' + k][i]), DEGREE) for k in ('u', 'v', 'w', 'phi')}
    u_x = float(spl['u'].derivative(1)(x))
    v_x, v_xx = float(spl['v'].derivative(1)(x)), float(spl['v'].derivative(2)(x))
    w_x, w_xx = float(spl['w'].derivative(1)(x)), float(spl['w'].derivative(2)(x))
    ph, ph_x, ph_xx = float(spl['phi'](x)), float(spl['phi'].derivative(1)(x)), float(spl['phi'].derivative(2)(x))
    y, z = np.asarray(yn) * cs, np.asarray(zn) * hs
    a = u_x - y * v_xx - z * w_xx - y * z * ph_xx
    b, cc = -v_x - z * ph_x, -w_x - y * ph_x
    d, e, g, k = v_x - z * ph_x, -ph, w_x + y * ph_x, ph
    E11 = a + 0.5 * (a * a + d * d + g * g)
    E12 = 0.5 * (b + d + a * b + g * k)
    E13 = 0.5 * (cc + g + a * cc + d * e)
    return ((E * E11) ** 2 + 3.0 * (2.0 * G) ** 2 * (E12 ** 2 + E13 ** 2)) / Y ** 2 / kb ** 2, float(cs), float(hs)


def main():
    post, out_path = sys.argv[1], sys.argv[2]
    sources = json.load(open(post))['sources']
    yn, zn = np.linspace(-0.5, 0.5, NY), np.linspace(-0.5, 0.5, NZ)
    Yg, Zg = np.meshgrid(yn, zn)                       # rows through the thickness, columns across the chord
    out = dict(ys=yn.tolist(), zs=zn.tolist(), points=[[a, t] for a, t in zip(ACROSS, THROUGH)])
    for name in ('initial', 'power', 'physical'):
        rec = records(sources[name])
        h, c = design_of(rec)
        res = {}
        for where, at in (('node', None), ('face', np.array([0.0]))):
            x, _, fi, _, _ = stress(rec, h, c, at=at)
            i = int(fi[:, :, 0].max(axis=1).argmax())      # the instant of the largest index there (hover: steady)
            grid, cs, hs = section(rec, h, c, float(x[0]), i, Yg, Zg)
            six, _, _ = section(rec, h, c, float(x[0]), i, np.array(ACROSS), np.array(THROUGH))
            check = float(np.abs(six - fi[i, :, 0]).max())
            assert check < 1e-12, (name, where, check)
            k = np.unravel_index(int(grid.argmax()), grid.shape)
            res[where] = dict(x=float(x[0]), instant=i, grid=np.round(grid, 6).tolist(), six=six.tolist(),
                              check=check, largest=float(grid.max()), at=[float(yn[k[1]]), float(zn[k[0]])],
                              least=float(grid.min()), spread_in_time=float(np.ptp(fi[:, :, 0].max(axis=1))))
            print(f'{name:9s} {where}: x {x[0] * 1e3:.3f} mm, instant {i}, six {np.round(six, 4).tolist()}, check {check:.1e}; '
                  f'grid largest {grid.max():.6f} at (y/c, z/h) = ({yn[k[1]]:+.3f}, {zn[k[0]]:+.3f}), least {grid.min():.4f}; '
                  f'largest of the six {six.max():.6f}')
        res.update(c=cs, h=hs)
        out[name] = res
    json.dump(out, open(out_path, 'w'))
    print('written', out_path)


if __name__ == '__main__':
    main()

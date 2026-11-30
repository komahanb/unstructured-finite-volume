"""VTK files of the rotor in hover for ParaView: the TACS case's rigid bodies placed by the program's body records, the
three rigid blades as boxes, and the flexible blade 0 at each design as a closed prism per strip, its six section
points at every station, with the program's failure index on it. One instant per design, the last of the revolution
(360 degrees, as the 2019 paper's Fig. 14). The files are written by hand in VTK's XML format (binary, base64), so
that no VTK library is needed.

On the flexible blade the stations of a strip are its two edges and its four Gauss nodes. The arrays named *_nodes
take the program's values at the nodes and, at an edge, the values of the nearest node of the same strip, so that
ParaView's interpolation cannot show a value the program never evaluated. The array failure_index_spline is the same
law evaluated from the stored spline at every point, the edges included; at the root face it exceeds the first node.

    python3 -I rotor_vtk.py <initial run> <power-ruling run> <physical run> <mesh dir> <out dir>"""
import base64, json, os, re, struct, sys
import numpy as np
from scipy.interpolate import BSpline

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rotor_extract as rx                                   # noqa: E402

RUNS = dict(initial=sys.argv[1], power=sys.argv[2], physical=sys.argv[3])
MESH, OUT = sys.argv[4], sys.argv[5]
INSTANT = 12                                                 # the last instant, 360 degrees
PERIMETER = [0, 4, 1, 3, 5, 2]                               # section points 1, 5, 2, 4, 6, 3 around the rectangle
STRIP = rx.SPAN / rx.STRIPS
VTK_POLYGON, VTK_QUAD, VTK_HEXAHEDRON = 7, 9, 12


def rotation(e):
    """The rotation of Euler parameters e0..e3, from the reference axes to the current."""
    e0, e1, e2, e3 = e
    return np.array([[1 - 2 * (e2 * e2 + e3 * e3), 2 * (e1 * e2 - e0 * e3), 2 * (e1 * e3 + e0 * e2)],
                     [2 * (e1 * e2 + e0 * e3), 1 - 2 * (e1 * e1 + e3 * e3), 2 * (e2 * e3 - e0 * e1)],
                     [2 * (e1 * e3 - e0 * e2), 2 * (e2 * e3 + e0 * e1), 1 - 2 * (e1 * e1 + e2 * e2)]])


def placement(rec, name, k):
    """The reference centre, the current centre and the rotation of a body at instant k."""
    sc = rec['scene'][0]
    i = sc['bodies'].index(name)
    body = next(b for b in rec['body'] if b['name'] == name)
    c0 = np.array(sc['centres'][i])
    return c0, c0 + np.array(body['u'])[:, k], rotation(np.array(body['e'])[:, k])


def place(X, c0, c, R):
    return c + (np.asarray(X) - c0) @ R.T


def nastran(s):
    s = s.strip()
    try:
        return float(s)
    except ValueError:
        return float(re.sub(r'([0-9.])([+-]\d+)$', r'\1e\2', s))


def read_bdf(path):
    """The grid points and the corner nodes of the quadrilaterals and triangles of a Gmsh bulk data file."""
    ids, xyz, faces = [], [], []
    with open(path) as f:
        lines = f.read().split('\n')
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith('GRID*'):
            ids.append(int(line[8:24]))
            x1, x2 = nastran(line[40:56]), nastran(line[56:72])
            xyz.append((x1, x2, nastran(lines[i + 1][8:24])))
            i += 2
            continue
        if line.startswith('GRID'):
            ids.append(int(line[8:16]))
            xyz.append((nastran(line[24:32]), nastran(line[32:40]), nastran(line[40:48])))
        elif line[:8].strip() in ('CQUAD4', 'CQUAD8', 'CQUAD9'):
            faces.append([int(line[24 + 8 * j:32 + 8 * j]) for j in range(4)])
        elif line[:8].strip() in ('CTRIA3', 'CTRIA6'):
            faces.append([int(line[24 + 8 * j:32 + 8 * j]) for j in range(3)])
        i += 1
    where = {g: n for n, g in enumerate(ids)}
    used = sorted({g for face in faces for g in face})
    new = {g: n for n, g in enumerate(used)}
    points = np.array([xyz[where[g]] for g in used])
    return points, [[new[g] for g in face] for face in faces]


def b64(a):
    raw = np.ascontiguousarray(a).tobytes()
    return base64.b64encode(struct.pack('<Q', len(raw)) + raw).decode()


def data_array(name, a, comps=1):
    kind = {np.dtype('float64'): 'Float64', np.dtype('float32'): 'Float32', np.dtype('int64'): 'Int64',
            np.dtype('int32'): 'Int32', np.dtype('uint8'): 'UInt8'}[np.asarray(a).dtype]
    return (f'<DataArray type="{kind}" Name="{name}" NumberOfComponents="{comps}" format="binary">'
            f'{b64(a)}</DataArray>\n')


def write_vtu(path, points, cells, types, point_data=(), cell_data=()):
    conn = np.array([p for c in cells for p in c], dtype=np.int64)
    offsets = np.cumsum([len(c) for c in cells]).astype(np.int64)
    with open(path, 'w') as f:
        f.write('<?xml version="1.0"?>\n<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian" '
                'header_type="UInt64">\n<UnstructuredGrid>\n'
                f'<Piece NumberOfPoints="{len(points)}" NumberOfCells="{len(cells)}">\n<Points>\n')
        f.write(data_array('Points', np.asarray(points, dtype=np.float64), 3))
        f.write('</Points>\n<Cells>\n' + data_array('connectivity', conn) + data_array('offsets', offsets)
                + data_array('types', np.asarray(types, dtype=np.uint8)) + '</Cells>\n<PointData>\n')
        for name, a in point_data:
            a = np.asarray(a)
            f.write(data_array(name, a, a.shape[1] if a.ndim == 2 else 1))
        f.write('</PointData>\n<CellData>\n')
        for name, a in cell_data:
            f.write(data_array(name, np.asarray(a)))
        f.write('</CellData>\n</Piece>\n</UnstructuredGrid>\n</VTKFile>\n')


def blade_fields(rec, h, c, xs, strips, k):
    """At stations xs of the given strips, instant k, and each of the six section points: the failure index, the axial
    stress E E11, the tension at the centroid and the beam's displacement in the cap's axes."""
    st = rec['setup'][0]
    E, nu, Y, kb = st['modulus'], st['poisson'], st['yield'], st['ks_bound']
    G = E / (2.0 * (1.0 + nu))
    field = rec['field'][0]
    spl = {q: BSpline(rx.KNOTS, np.array(field['points_' + q][k]), rx.DEGREE) for q in ('u', 'v', 'w', 'phi')}
    u, v, w, ph = (spl[q](xs) for q in ('u', 'v', 'w', 'phi'))
    u_x, v_x, w_x, ph_x = (spl[q].derivative(1)(xs) for q in ('u', 'v', 'w', 'phi'))
    v_xx, w_xx, ph_xx = (spl[q].derivative(2)(xs) for q in ('v', 'w', 'phi'))
    cs, hs = c[strips], h[strips]
    fi, axial, disp = [], [], []
    for a_, t_ in zip(rx.ACROSS, rx.THROUGH):
        y, z = a_ * cs, t_ * hs
        a = u_x - y * v_xx - z * w_xx - y * z * ph_xx
        b, cc = -v_x - z * ph_x, -w_x - y * ph_x
        d, e, g, kk = v_x - z * ph_x, -ph, w_x + y * ph_x, ph
        E11 = a + 0.5 * (a * a + d * d + g * g)
        E12 = 0.5 * (b + d + a * b + g * kk)
        E13 = 0.5 * (cc + g + a * cc + d * e)
        fi.append(((E * E11) ** 2 + 3.0 * (2.0 * G) ** 2 * (E12 ** 2 + E13 ** 2)) / Y ** 2 / kb ** 2)
        axial.append(E * E11)
        disp.append(np.stack([u - y * v_x - z * w_x - y * z * ph_x, v - z * ph, w + y * ph], axis=1))
    tension = E * (u_x + 0.5 * (u_x * u_x + v_x * v_x + w_x * w_x))
    return np.array(fi), np.array(axial), tension, np.array(disp)       # (6, n), (6, n), (n,), (6, n, 3)


def flexible_blade(name, run, path):
    rec = rx.records(run)
    h, c = rx.design_of(rec)
    field = rec['field'][0]
    xn = np.array([n[0] for n in field['nodes']])
    root = np.array(field['root'])
    axes = np.array(field['axes'])
    c0, cc, R = placement(rec, field['host'], INSTANT)
    xs, strips, nearest = [], [], []
    for k in range(rx.STRIPS):
        nodes = list(range(4 * k, 4 * k + 4))
        for x, near in ((k * STRIP, nodes[0]), *((xn[n], n) for n in nodes), ((k + 1) * STRIP, nodes[3])):
            xs.append(x), strips.append(k), nearest.append(near)
    xs, strips, nearest = np.array(xs), np.array(strips), np.array(nearest)
    fi_s, ax_s, ten_s, disp = blade_fields(rec, h, c, xs, strips, INSTANT)
    fi_n, ax_n, ten_n, _ = blade_fields(rec, h, c, xn, np.arange(xn.size) // 4, INSTANT)
    n_st = xs.size
    pts, d_out, f_s, f_n, a_n, t_n = [], [], [], [], [], []
    for s in range(n_st):
        for j in PERIMETER:
            y, z = rx.ACROSS[j] * c[strips[s]], rx.THROUGH[j] * h[strips[s]]
            X = root + axes.T @ np.array([xs[s], y, z])
            pts.append(place(X, c0, cc, R))
            d_out.append(R @ (axes.T @ disp[j, s]))
            f_s.append(fi_s[j, s]), f_n.append(fi_n[j, nearest[s]]), a_n.append(ax_n[j, nearest[s]] / 1e6)
            t_n.append(ten_n[nearest[s]] / 1e6)
    cells, types, cstrip = [], [], []
    for k in range(rx.STRIPS):
        first = 6 * k                                            # six stations a strip
        for s in range(first, first + 5):
            for p in range(6):
                q = (p + 1) % 6
                cells.append([6 * s + p, 6 * (s + 1) + p, 6 * (s + 1) + q, 6 * s + q]); types.append(VTK_QUAD)
                cstrip.append(k + 1)
        for s in (first, first + 5):
            cells.append([6 * s + p for p in range(6)]); types.append(VTK_POLYGON); cstrip.append(k + 1)
    f_n = np.array(f_n)
    cstrip = np.array(cstrip, dtype=np.int32)
    write_vtu(path, np.array(pts), cells, types,
              point_data=[('failure_index_nodes', f_n), ('stress_ratio_nodes', np.sqrt(f_n)),
                          ('von_mises_MPa_nodes', 87.5 * np.sqrt(f_n)), ('axial_stress_MPa_nodes', np.array(a_n)),
                          ('tension_MPa_nodes', np.array(t_n)), ('failure_index_spline', np.array(f_s)),
                          ('displacement', np.array(d_out))],
              cell_data=[('strip', cstrip), ('chord_cm', 100.0 * c[cstrip - 1]),
                         ('thickness_cm', 100.0 * h[cstrip - 1])])
    return dict(peak_nodes=float(f_n.max()), peak_spline=float(np.max(f_s)), root_face=float(fi_s[:, 0].max()),
                tip=place(root + axes.T @ np.array([rx.SPAN, 0, 0]), c0, cc, R).tolist(),
                root=place(root, c0, cc, R).tolist())


def main():
    os.makedirs(os.path.join(OUT, 'assembly'), exist_ok=True)
    phys = rx.records(RUNS['physical'])
    sc = phys['scene'][0]
    # the bodies' placements are kinematic in hover: the same in every run to round-off
    spread = 0.0
    for name in RUNS:
        rec = rx.records(RUNS[name])
        if 'body' not in rec:
            continue
        for b in rec['body']:
            p = next(q for q in phys['body'] if q['name'] == b['name'])
            spread = max(spread, float(np.abs(np.array(b['u']) - np.array(p['u'])).max()),
                         float(np.abs(np.array(b['e']) - np.array(p['e'])).max()))
    # checks of the placement: the cap meets the blade root, and the root turns a quarter in a quarter revolution
    c0, cc, R = placement(phys, 'cap_0', 3)
    quarter = place([0.44, 0.0, 0.9], c0, cc, R)
    cap_points, _ = read_bdf(os.path.join(MESH, 'bcap0.bdf'))
    report = dict(placement_spread=spread, root_at_90deg=quarter.tolist(),
                  cap0_box=[cap_points.min(axis=0).tolist(), cap_points.max(axis=0).tolist()])
    blocks = []
    for i, (name, mesh) in enumerate(zip(sc['bodies'], sc['meshes'])):
        if not mesh:
            continue
        pts, faces = read_bdf(os.path.join(MESH, mesh))
        c0, cc, R = placement(phys, name, INSTANT)
        write_vtu(os.path.join(OUT, 'assembly', name + '.vtu'), place(pts, c0, cc, R), faces,
                  [VTK_QUAD if len(f) == 4 else 5 for f in faces], cell_data=[('body', np.full(len(faces), i, np.int32))])
        blocks.append(name)
    # the rigid blades: boxes of the scene, corners ordered span fastest, then chord, then thickness
    pts, cells = [], []
    for j, name in enumerate(('blade_90', 'blade_180', 'blade_270')):
        box = np.array(sc['boxes'][8 * (j + 1):8 * (j + 2)])
        c0, cc, R = placement(phys, name, INSTANT)
        start = len(pts)
        pts.extend(place(box, c0, cc, R))
        cells.append([start + q for q in (0, 1, 3, 2, 4, 5, 7, 6)])
    write_vtu(os.path.join(OUT, 'rigid_blades.vtu'), np.array(pts), cells, [VTK_HEXAHEDRON] * 3,
              cell_data=[('blade', np.array([90, 180, 270], dtype=np.int32))])
    report['blades'] = {}
    for name, run in RUNS.items():
        report['blades'][name] = flexible_blade(name, run, os.path.join(OUT, f'blade_{name}.vtu'))
        with open(os.path.join(OUT, f'rotor_{name}.vtm'), 'w') as f:
            f.write('<?xml version="1.0"?>\n<VTKFile type="vtkMultiBlockDataSet" version="1.0" byte_order="LittleEndian">'
                    '\n<vtkMultiBlockDataSet>\n<Block index="0" name="assembly">\n')
            for j, b in enumerate(blocks):
                f.write(f'<DataSet index="{j}" name="{b}" file="assembly/{b}.vtu"/>\n')
            f.write('</Block>\n<Block index="1" name="rigid blades">\n<DataSet index="0" name="blades 90, 180, 270" '
                    'file="rigid_blades.vtu"/>\n</Block>\n<Block index="2" name="flexible blade">\n'
                    f'<DataSet index="0" name="blade 0" file="blade_{name}.vtu"/>\n</Block>\n'
                    '</vtkMultiBlockDataSet>\n</VTKFile>\n')
    # ParaView presets of the page's scale: seven sevenths of the bound and the critical red above it
    ramps = dict(light=['#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e'],
                 dark=['#0e3d7e', '#1757ac', '#2370cd', '#338ced', '#6aabf1', '#9dc8f7', '#cce3fd'])
    for mode, ramp in ramps.items():
        rgb = []
        for b, col in enumerate(ramp + ['#dc3c3d']):
            r, g_, bb = (int(col[i:i + 2], 16) / 255.0 for i in (1, 3, 5))
            rgb += [b / 7.0, r, g_, bb, (b + 1) / 7.0 - 1e-6, r, g_, bb]
        json.dump([dict(Name=f'rotor failure index ({mode})', ColorSpace='RGB', NanColor=[0.5, 0.5, 0.5],
                        RGBPoints=rgb)], open(os.path.join(OUT, f'failure_index_{mode}.json'), 'w'), indent=1)
    json.dump(report, open(os.path.join(OUT, 'report.json'), 'w'), indent=1)
    print(json.dumps(report, indent=1))


if __name__ == '__main__':
    main()

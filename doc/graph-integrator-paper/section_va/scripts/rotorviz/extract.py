"""Scene data for the rotor contour figure: the assembly meshes (once) and, for each design, the
poses of the rigid bodies and the deformed blade surfaces with their fields, at one instant of the
longitudinal maneuver."""
import gzip, json, os, sys, base64, numpy as np

# usage: python3 extract.py runs_dir initial_run optimized_run work_dir [mesh_dir]
RUNS, INITIAL, OPTIMIZED, WORK = sys.argv[1:5]
MESH = sys.argv[5] if len(sys.argv) > 5 else os.path.expanduser('~/_git/rotorcraft-optimization/deterministic-optimization/data/mesh')
SCEN = 'longitudinal'


def read_bdf(path):
    """GRID (short or long format) and CQUAD9 corner nodes; returns vertices and triangle indices."""
    ids, xyz, quads = [], [], []
    lines = open(path).read().splitlines()
    i = 0
    while i < len(lines):
        l = lines[i]
        if l.startswith('GRID*'):
            nid = int(l[8:24]); x = float(l[40:56]); y = float(l[56:72]); z = float(lines[i + 1][8:24])
            ids.append(nid); xyz.append((x, y, z)); i += 2; continue
        if l.startswith('GRID'):
            nid = int(l[8:16]); x = float(l[24:32]); y = float(l[32:40]); z = float(l[40:48])
            ids.append(nid); xyz.append((x, y, z)); i += 1; continue
        if l.startswith('CQUAD9'):
            f = [l[k:k + 8] for k in range(8, 72, 8)]
            n = [int(f[2]), int(f[3]), int(f[4]), int(f[5])]
            quads.append(n); i += 1; continue
        i += 1
    pos = {nid: k for k, nid in enumerate(ids)}
    xyz = np.array(xyz, dtype=np.float64)
    q = np.array([[pos[a] for a in qq] for qq in quads], dtype=np.int64)
    used = np.unique(q)
    remap = -np.ones(len(xyz), dtype=np.int64); remap[used] = np.arange(len(used))
    q = remap[q]
    tri = np.concatenate([q[:, [0, 1, 2]], q[:, [0, 2, 3]]])
    return xyz[used], tri


def b64(a, dt):
    return base64.b64encode(np.ascontiguousarray(a, dtype=dt).tobytes()).decode()


def rotation(e):
    h, a, b, c = e
    return np.array([[1 - 2 * (b * b + c * c), 2 * (a * b - h * c), 2 * (a * c + h * b)],
                     [2 * (a * b + h * c), 1 - 2 * (a * a + c * c), 2 * (b * c - h * a)],
                     [2 * (a * c - h * b), 2 * (b * c + h * a), 1 - 2 * (a * a + b * b)]])


def records(run):
    out = {'body': {}, 'field': {}, 'stress': {}}
    path = f'{RUNS}/{run}/rotorcraft_dynamics.jsonl'
    with (open(path) if os.path.exists(path) else gzip.open(path + '.gz', 'rt')) as f:
        for l in f:
            d = json.loads(l)
            k = d['record']
            if k in ('setup', 'scene'):
                out[k] = d
            elif d.get('scenario') != SCEN:
                continue
            elif k == 'body':
                out['body'][d['name']] = d
            elif k == 'field':
                out['field'][d['blade']] = d
            elif k == 'stress':
                out['stress'][d['blade']] = d
            elif k == 'march':
                out['march'] = d
    return out


def design(run, instant):
    r = records(run)
    sc, st = r['scene'], r['setup']
    centre = {b: np.array(c) for b, c in zip(sc['bodies'], sc['centres'])}
    turn = {b: np.array(t) for b, t in zip(sc['bodies'], sc['mesh_turns'])}
    mesh = {b: m for b, m in zip(sc['bodies'], sc['meshes'])}
    poses = []
    for b in sc['bodies']:
        B = r['body'][b]
        u = np.array(B['u'])[:, instant]; e = np.array(B['e'])[:, instant]
        R = rotation(e); r0 = centre[b]; o = r0 + u
        T = turn[b][:9].reshape(3, 3); tau = turn[b][9:]
        M = np.eye(4); M[:3, :3] = R @ T; M[:3, 3] = o + R @ (tau - r0)
        poses.append({'name': b, 'mesh': mesh[b], 'matrix': M.T.flatten().tolist()})   # column-major for three.js
    thick = np.array(st['thickness']).ravel(); chord = np.array(st['chord']).ravel()
    root, tip = st['root'], st['tip']; L = tip - root; nstrip = len(thick)
    ring_order = [0, 4, 1, 3, 5, 2]          # the six section points around the perimeter
    blades = []
    for bl in ('0', '90', '180', '270'):
        F, S = r['field'][bl], r['stress'][bl]
        host = F['host']; H = r['body'][host]
        Rh = rotation(np.array(H['e'])[:, instant]); oh = centre[host] + np.array(H['u'])[:, instant]
        a = np.array(F['axes']); X0 = np.array(F['root'])
        nodes = np.array(F['nodes']).ravel()
        val = {f: np.array(F['nodes_' + f])[instant] for f in ('u', 'v', 'w', 'phi')}
        end = {f: np.array(F['points_' + f])[instant][-1] for f in ('u', 'v', 'w', 'phi')}
        s = np.concatenate([[0.0], nodes, [L]])
        fld = {f: np.concatenate([[0.0], val[f], [end[f]]]) for f in val}
        sec = np.array(S['section'])[ring_order]
        sig = np.array(S['greatest']) / S['yield']                       # (32, 6), over the revolution
        sig = np.concatenate([sig[:1], sig, sig[-1:]])[:, ring_order]
        strip = np.minimum((s / (L / nstrip)).astype(int), nstrip - 1)
        verts, cols_sig, cols_w = [], [], []
        for j, sj in enumerate(s):
            c, h = chord[strip[j]], thick[strip[j]]
            base = X0 + sj * a[0]
            for k, (yy, zz) in enumerate(sec):
                y, z = yy * c, zz * h
                X = base + y * a[1] + z * a[2]
                p = fld['u'][j] * a[0] + (fld['v'][j] - z * fld['phi'][j]) * a[1] + (fld['w'][j] + y * fld['phi'][j]) * a[2]
                verts.append(oh + Rh @ (X + p - centre[host]))
                cols_sig.append(sig[j, k]); cols_w.append(fld['w'][j])
        n = len(s); m = len(sec); tri = []
        for j in range(n - 1):
            for k in range(m):
                a0, a1 = j * m + k, j * m + (k + 1) % m
                b0, b1 = a0 + m, a1 + m
                tri += [[a0, b0, b1], [a0, b1, a1]]
        cap0 = [[0, k, k + 1] for k in range(1, m - 1)]
        capn = [[(n - 1) * m, (n - 1) * m + k + 1, (n - 1) * m + k] for k in range(1, m - 1)]
        tri = np.array(tri + cap0 + capn)
        blades.append({'blade': bl, 'pos': b64(np.array(verts), '<f4'), 'idx': b64(tri, '<u4'), 'sig': b64(np.array(cols_sig), '<f4'),
                       'w': b64(np.array(cols_w), '<f4'), 'nv': len(verts), 'ni': int(tri.size),
                       'sig_max': float(sig.max()), 'w_tip': float(fld['w'][-1])})
    peak = {bl: (r['stress'][bl]['peak'] / r['stress'][bl]['yield'], r['stress'][bl]['peak_angle']) for bl in r['stress']}
    return {'poses': poses, 'blades': blades, 'angle': float(r['march']['angle'][instant]), 'peak': peak}


if __name__ == '__main__':
    out = {}
    # the instant of the greatest stress of the optimized design in the longitudinal maneuver
    for name, run in (('initial', INITIAL), ('optimized', OPTIMIZED)):
        r = records(run)
        ang = np.array(r['march']['angle'])
        pk = max(r['stress'].values(), key=lambda S: S['peak'])
        print(name, 'peak blade', pk['blade'], pk['peak'] / pk['yield'], 'at', pk['peak_angle'])
    r = records(OPTIMIZED); ang = np.array(r['march']['angle'])
    pk = max(r['stress'].values(), key=lambda S: S['peak'])
    inst = int(np.argmin(np.abs(ang - pk['peak_angle'])))
    print('instant', inst, ang[inst])
    for name, run in (('initial', INITIAL), ('optimized', OPTIMIZED)):
        out[name] = design(run, inst)
        print(name, [round(b['sig_max'], 3) for b in out[name]['blades']], [round(b['w_tip'], 4) for b in out[name]['blades']])
    meshes = {}
    for p in out['initial']['poses']:
        if p['mesh'] and p['mesh'] not in meshes:
            v, t = read_bdf(f"{MESH}/{p['mesh']}")
            meshes[p['mesh']] = {'pos': b64(v, '<f4'), 'idx': b64(t, '<u4'), 'nv': len(v), 'ni': int(t.size)}
            print(p['mesh'], len(v), len(t))
    open(f'{WORK}/scene.js', 'w').write('const SCENE = ' + json.dumps({'designs': out, 'meshes': meshes}) + ';\n')

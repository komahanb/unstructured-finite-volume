"""A time series of paraview drawings as glTF frames, for a headset's browser.

The writer of src/view_paraview_writer.f90 draws a mesh and its fields as one .vtu file at each instant,
ascii or binary (base64 within the elements, a UInt32 byte count before the bytes), and names the instants in
one .pvd collection. A headset's browser reads neither. This script reads them and writes, beside a manifest,
one binary glTF (.glb) per instant: the drawing's surface as triangles, and each field as a custom attribute
of the vertices, so that the page colours the surface by any field without a second conversion.

    python3 series_to_gltf.py rotor.pvd out/            a collection: every instant
    python3 series_to_gltf.py field_0001.vtu out/       one drawing: one instant
    python3 series_to_gltf.py 'field_*.vtu' out/        a pattern: its files in order, the instant their place
    python3 series_to_gltf.py rotor.pvd out/ --every 4  every fourth instant, for a long or a large series
    python3 series_to_gltf.py rotor.pvd out/ --fields q,q2   these fields alone; the cells' volume when named

The surface. A cell of a surface (triangle, quadrangle, polygon) is drawn as it is. A cell of a volume
(tetrahedron, hexahedron, wedge, pyramid, voxel) is drawn by its faces on the boundary of the drawing, namely
the faces that no other cell shares, since a headset shows the outside of a volume alone. Lines and vertices are
not drawn, and the manifest counts them.

The fields. A cell field is constant on its cell: every face of a cell has vertices of its own, so that the
colour does not bleed across cells. A field of the points is read at the point each vertex came from. A field
of three components is written whole, and the page colours it by its magnitude. Each field's range is taken
over every instant, so that one colour means one value throughout the motion.

The manifest, series.json, names the frames with their instants and files, the fields with their kind, their
components and their range, the bounds of the drawing over every instant, and the drawing's up axis (z).
The frames' coordinates are those of the drawing, unscaled, less its origin: the centre of the first frame's
bounds, subtracted in double precision before the frames are written in single precision, so that a drawing
far from its coordinates' origin (a body in orbit about a planet) keeps its detail. The manifest records the
origin; the page places the drawing in the room.

It uses numpy alone.
"""
import argparse
import base64
import glob
import json
import os
import re
import struct
import sys
import xml.etree.ElementTree as ET

import numpy as np

# ---------------------------------------------------------------------------
# The paraview file
# ---------------------------------------------------------------------------

NUMPY_TYPE = {'Float64': '<f8', 'Float32': '<f4', 'Int64': '<i8', 'Int32': '<i4', 'Int16': '<i2', 'Int8': '<i1',
              'UInt64': '<u8', 'UInt32': '<u4', 'UInt16': '<u2', 'UInt8': '<u1'}


def array_of(element, header):
    """The values of one DataArray, ascii or binary, as a flat numpy array."""
    kind = np.dtype(NUMPY_TYPE[element.get('type')])
    form = element.get('format', 'ascii')
    text = element.text or ''
    if form == 'ascii':
        # the writer writes three digits of exponent; numpy reads them as written
        return np.array(text.split(), dtype=np.float64).astype(kind)
    if form == 'binary':
        raw = base64.b64decode(''.join(text.split()))
        size = np.dtype(header).itemsize
        count = int(np.frombuffer(raw[:size], dtype=header)[0])
        return np.frombuffer(raw[size:size + count], dtype=kind).copy()
    raise ValueError('a DataArray of format %s: only ascii and binary within the element are read' % form)


def drawing(path):
    """One .vtu file: its points (n, 3), its cells (connectivity, offsets, types) and its fields."""
    root = ET.parse(path).getroot()
    if root.get('type') != 'UnstructuredGrid':
        raise ValueError('%s: an UnstructuredGrid is read, not %s' % (path, root.get('type')))
    if root.get('compressor'):
        raise ValueError('%s: a compressed file is not read' % path)
    header = '<u8' if root.get('header_type') == 'UInt64' else '<u4'
    pieces = root.findall('./UnstructuredGrid/Piece')
    if len(pieces) != 1:
        raise ValueError('%s: one piece is read, not %d' % (path, len(pieces)))
    piece = pieces[0]
    points = array_of(piece.find('./Points/DataArray'), header).astype(np.float64).reshape(-1, 3)
    cells = {a.get('Name'): array_of(a, header).astype(np.int64) for a in piece.findall('./Cells/DataArray')}
    fields = []
    for kind, where in (('cell', 'CellData'), ('point', 'PointData')):
        for a in piece.findall('./%s/DataArray' % where):
            components = int(a.get('NumberOfComponents', '1'))
            values = array_of(a, header).astype(np.float64).reshape(-1, components)
            # the writer pads a label to its width: 'q0      '
            fields.append({'name': a.get('Name', '').strip(), 'kind': kind, 'values': values})
    return points, cells['connectivity'], cells['offsets'], cells['types'], fields


def instants(source):
    """The files of the series with their instants: a .pvd's collection, one .vtu, or a pattern of them."""
    if source.endswith('.pvd'):
        here = os.path.dirname(os.path.abspath(source))
        sets = ET.parse(source).getroot().findall('./Collection/DataSet')
        found = [(float(s.get('timestep', k)), os.path.join(here, s.get('file'))) for k, s in enumerate(sets)]
    else:
        files = sorted(glob.glob(source))
        if not files:
            raise ValueError('no file matches %s' % source)
        found = [(float(k), f) for k, f in enumerate(files)]
    absent = [f for _, f in found if not os.path.exists(f)]
    if absent:
        raise ValueError('%d of the series\' %d files are absent, the first %s' % (len(absent), len(found), absent[0]))
    return found


# ---------------------------------------------------------------------------
# The surface
# ---------------------------------------------------------------------------

# paraview's cell types: the faces of a volume cell, each a cycle of its corners outward
FACES = {
    10: [(0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2)],                                                  # tetrahedron
    11: [(0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5)],            # voxel
    12: [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)],            # hexahedron
    13: [(0, 1, 2), (3, 5, 4), (0, 3, 4, 1), (1, 4, 5, 2), (2, 5, 3, 0)],                               # wedge
    14: [(0, 3, 2, 1), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)],                                     # pyramid
}
# the surface cells: the cycle of the corners, the pixel's tensor order reordered
SURFACE = {5: None, 7: None, 8: (0, 1, 3, 2), 9: None}
# drawn by no face
UNDRAWN = {0: 'empty', 1: 'vertex', 2: 'vertices', 3: 'line', 4: 'polyline'}


def faces(connectivity, offsets, types):
    """The faces drawn: a list of (cell, corners), the corners a cycle of point indices.

    A face of a volume cell is drawn when no other cell has the same corners; a surface cell is drawn whole.
    """
    starts = np.concatenate([[0], offsets[:-1]])
    counts = offsets - starts
    drawn = []                       # (cells (m,), corners (m, k)), several k
    undrawn = {}
    candidates = {}                  # k -> list of (cells, corners) of volume faces of k corners
    for t in np.unique(types):
        which = np.nonzero(types == t)[0]
        t = int(t)
        if t in FACES:
            n = counts[which[0]]
            if np.any(counts[which] != n):
                raise ValueError('cells of type %d with different numbers of corners' % t)
            corners = connectivity[starts[which][:, None] + np.arange(n)[None, :]]
            for face in FACES[t]:
                candidates.setdefault(len(face), []).append((which, corners[:, list(face)]))
        elif t in SURFACE:
            order = SURFACE[t]
            if t == 7:
                for c in which:
                    drawn.append((np.array([c]), connectivity[starts[c]:offsets[c]][None, :]))
            else:
                n = counts[which[0]]
                corners = connectivity[starts[which][:, None] + np.arange(n)[None, :]]
                drawn.append((which, corners if order is None else corners[:, list(order)]))
        else:
            name = UNDRAWN.get(t, 'type %d' % t)
            undrawn[name] = undrawn.get(name, 0) + len(which)
    for k, groups in candidates.items():
        cells = np.concatenate([g[0] for g in groups])
        corners = np.concatenate([g[1] for g in groups])
        key = np.sort(corners, axis=1)
        _, inverse, count = np.unique(key, axis=0, return_inverse=True, return_counts=True)
        once = count[inverse.reshape(-1)] == 1
        drawn.append((cells[once], corners[once]))
    return drawn, undrawn


def triangles(drawn):
    """The faces as triangles with vertices of their own: the cell and the point of each vertex, and the
    triangles as triples of vertices. A face of k corners is a fan of k - 2 triangles about its first corner."""
    cell_of, point_of, index = [], [], []
    base = 0
    for cells, corners in drawn:
        m, k = corners.shape
        if m == 0:
            continue
        cell_of.append(np.repeat(cells, k))
        point_of.append(corners.reshape(-1))
        fan = np.array([(0, j, j + 1) for j in range(1, k - 1)])          # (k - 2, 3)
        index.append((base + k * np.arange(m)[:, None, None] + fan[None, :, :]).reshape(-1, 3))
        base += m * k
    if not index:
        return np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros((0, 3), np.int64)
    return np.concatenate(cell_of), np.concatenate(point_of), np.concatenate(index)


# ---------------------------------------------------------------------------
# The binary glTF
# ---------------------------------------------------------------------------

def attribute_name(name):
    """A field's name as a custom attribute of glTF: an underscore, then the name in capitals, letters,
    digits and underscores alone."""
    return '_' + (re.sub(r'[^A-Za-z0-9_]', '_', name).upper() or 'FIELD')


def glb(path, positions, index, attributes):
    """Writes one mesh of triangles: positions (n, 3), index (m, 3), attributes {name: (n, c)}, as float32
    and uint32 in one buffer."""
    chunks, views, accessors = [], [], []

    def add(array, target, component, kind, minmax=False):
        data = np.ascontiguousarray(array).tobytes()
        offset = sum(len(c) for c in chunks)
        chunks.append(data + b'\0' * (-len(data) % 4))
        views.append({'buffer': 0, 'byteOffset': offset, 'byteLength': len(data), 'target': target})
        accessor = {'bufferView': len(views) - 1, 'componentType': component, 'count': int(array.shape[0]),
                    'type': kind}
        if minmax:
            accessor['min'] = [float(v) for v in array.min(axis=0)]
            accessor['max'] = [float(v) for v in array.max(axis=0)]
        accessors.append(accessor)
        return len(accessors) - 1

    ARRAY, ELEMENTS, FLOAT, UINT = 34962, 34963, 5126, 5125
    kinds = {1: 'SCALAR', 2: 'VEC2', 3: 'VEC3', 4: 'VEC4'}
    primitive = {'attributes': {'POSITION': add(positions.astype(np.float32), ARRAY, FLOAT, 'VEC3', minmax=True)},
                 'indices': add(index.astype(np.uint32).reshape(-1), ELEMENTS, UINT, 'SCALAR'), 'mode': 4}
    for name, values in attributes.items():
        primitive['attributes'][name] = add(values.astype(np.float32), ARRAY, FLOAT, kinds[values.shape[1]])
    binary = b''.join(chunks)
    document = {'asset': {'version': '2.0', 'generator': 'series_to_gltf.py'}, 'scene': 0,
                'scenes': [{'nodes': [0]}], 'nodes': [{'mesh': 0}], 'meshes': [{'primitives': [primitive]}],
                'buffers': [{'byteLength': len(binary)}], 'bufferViews': views, 'accessors': accessors}
    text = json.dumps(document, separators=(',', ':')).encode()
    text += b' ' * (-len(text) % 4)
    with open(path, 'wb') as out:
        out.write(struct.pack('<III', 0x46546C67, 2, 12 + 8 + len(text) + 8 + len(binary)))
        out.write(struct.pack('<II', len(text), 0x4E4F534A) + text)
        out.write(struct.pack('<II', len(binary), 0x004E4942) + binary)


# ---------------------------------------------------------------------------
# The series
# ---------------------------------------------------------------------------

def convert(source, out, name='frame', every=1, chosen=None):
    os.makedirs(out, exist_ok=True)
    series = instants(source)[::every]
    frames, fields, low, high, undrawn_all, triangles_most = [], {}, None, None, {}, 0
    origin, written = None, 0
    for k, (time, path) in enumerate(series):
        points, connectivity, offsets, types, values = drawing(path)
        drawn, undrawn = faces(connectivity, offsets, types)
        cell_of, point_of, index = triangles(drawn)
        if origin is None:
            origin = (points.min(axis=0) + points.max(axis=0)) / 2 if len(points) else np.zeros(3)
        positions = points[point_of] - origin
        attributes = {}
        if chosen is not None:
            absent = sorted(set(chosen) - {f['name'] for f in values})
            if absent:
                raise ValueError('%s has no field %s' % (os.path.basename(path), ', '.join(absent)))
            values = [f for f in values if f['name'] in chosen]
        for f in values:
            at = f['values'][cell_of] if f['kind'] == 'cell' else f['values'][point_of]
            label = attribute_name(f['name'])
            attributes[label] = at
            entry = fields.setdefault(label, {'name': f['name'], 'attribute': label, 'kind': f['kind'],
                                              'components': at.shape[1], 'min': np.inf, 'max': -np.inf})
            if len(at):
                size = np.linalg.norm(at, axis=1) if at.shape[1] > 1 else at[:, 0]
                entry['min'] = min(entry['min'], float(np.nanmin(size)))
                entry['max'] = max(entry['max'], float(np.nanmax(size)))
        if len(positions):
            low = positions.min(axis=0) if low is None else np.minimum(low, positions.min(axis=0))
            high = positions.max(axis=0) if high is None else np.maximum(high, positions.max(axis=0))
        for key, count in undrawn.items():
            undrawn_all[key] = max(undrawn_all.get(key, 0), count)
        triangles_most = max(triangles_most, len(index))
        file = '%s_%04d.glb' % (name, k + 1)
        glb(os.path.join(out, file), positions, index, attributes)
        written += os.path.getsize(os.path.join(out, file))
        frames.append({'time': time, 'file': file, 'triangles': int(len(index))})
        print('%s  t = %.6g  %d triangles' % (file, time, len(index)), file=sys.stderr)
    if low is None:
        raise ValueError('the series draws no surface: its cells are lines or vertices alone')
    manifest = {'source': os.path.basename(source), 'up': 'z', 'origin': [float(v) for v in origin], 'frames': frames,
                'fields': [f for f in fields.values() if np.isfinite(f['min'])],
                'bounds': {'min': [float(v) for v in low], 'max': [float(v) for v in high]},
                'undrawn': undrawn_all, 'triangles_most': triangles_most, 'bytes': written}
    with open(os.path.join(out, 'series.json'), 'w') as f:
        json.dump(manifest, f, indent=1)
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('source', help='a .pvd collection, one .vtu file, or a quoted pattern of .vtu files')
    parser.add_argument('out', help='the directory of the frames and series.json')
    parser.add_argument('--name', default='frame', help='the frames\' name, frame_0001.glb first')
    parser.add_argument('--every', type=int, default=1, help='every n-th instant, the first among them')
    parser.add_argument('--fields', help='the fields written, separated by commas; every field when omitted')
    args = parser.parse_args()
    try:
        if args.every < 1:
            raise ValueError('--every takes a whole number from 1')
        chosen = [f.strip() for f in args.fields.split(',') if f.strip()] if args.fields else None
        m = convert(args.source, args.out, args.name, args.every, chosen)
    except (ValueError, OSError, ET.ParseError) as e:
        sys.exit('series_to_gltf: %s' % e)
    print('%d frames, %.1f MB, at most %d triangles a frame, fields: %s%s' % (
        len(m['frames']), m['bytes'] / 1e6, m['triangles_most'], ', '.join(f['name'] for f in m['fields']) or 'none',
        ''.join('; %d %s cells not drawn' % (n, k) for k, n in m['undrawn'].items())))
    if m['triangles_most'] > 500000:
        print('a frame of more than 500 000 triangles may not keep the headset\'s rate; draw fewer cells',
              file=sys.stderr)
    # the page loads every frame into the memory of one tab of the headset's browser: a rough guard
    if m['bytes'] > 1e9:
        print('the series is %.1f GB: more than a headset\'s browser tab is likely to load; write fewer fields with '
              '--fields or fewer instants with --every' % (m['bytes'] / 1e9), file=sys.stderr)


if __name__ == '__main__':
    main()

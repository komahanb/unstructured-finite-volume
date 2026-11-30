"""Renders of the rotor in hover from the VTK files of rotor_vtk.py, in the manner of the 2019 paper's Fig. 14: the
assembly in gray, the three rigid blades in a darker gray, and the flexible blade 0 coloured by the program's failure
index on the page's scale, a full view from above and a close view of the root from below, for each design, in light
and dark variants on transparent backgrounds. Writes labels.json with the image positions of the labels.
    PYTHONPATH=/usr/lib/python3/dist-packages pvbatch --force-offscreen-rendering rotor_render.py <vtk dir> <out dir>"""
import json, os, sys
from paraview.simple import (CreateView, XMLMultiBlockDataReader, XMLUnstructuredGridReader, WarpByVector, Show,
                             Hide, ColorBy, GetColorTransferFunction, Render, SaveScreenshot, ExtractSurface,
                             FeatureEdges, SaveState)
from vtkmodules.vtkRenderingCore import vtkCoordinate

VTK, OUT = os.path.abspath(sys.argv[1]), sys.argv[2]
os.makedirs(OUT, exist_ok=True)
DESIGNS = ['initial', 'power', 'physical']
RAMPS = dict(light=['#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e'],
             dark=['#0e3d7e', '#1757ac', '#2370cd', '#338ced', '#6aabf1', '#9dc8f7', '#cce3fd'])
CRITICAL = '#dc3c3d'
GRAY = dict(light=('#bfc2c6', '#92969b'), dark=('#8c9095', '#6f7378'))     # the assembly, the rigid blades
VIEWS = dict(full=dict(size=(1400, 980), focal=(0.05, 0.0, 0.62), position=(4.0, -4.6, 3.6), angle=24.0),
             root=dict(size=(1000, 680), focal=(0.555, 0.0, 0.893), position=(0.835, 0.355, 0.715), angle=29.0))


def rgb(col):
    return [int(col[i:i + 2], 16) / 255.0 for i in (1, 3, 5)]


assembly = os.path.join(VTK, 'assembly.vtm')
if not os.path.exists(assembly):
    names = sorted(f[:-4] for f in os.listdir(os.path.join(VTK, 'assembly')) if f.endswith('.vtu'))
    with open(assembly, 'w') as f:
        f.write('<?xml version="1.0"?>\n<VTKFile type="vtkMultiBlockDataSet" version="1.0" byte_order="LittleEndian">\n'
                '<vtkMultiBlockDataSet>\n')
        for j, n in enumerate(names):
            f.write(f'<DataSet index="{j}" name="{n}" file="assembly/{n}.vtu"/>\n')
        f.write('</vtkMultiBlockDataSet>\n</VTKFile>\n')

report = json.load(open(os.path.join(VTK, 'report.json')))
view = CreateView('RenderView')
view.OrientationAxesVisibility = 0
Render(view)                                                 # the first render resets the camera; spend it here
asm = XMLMultiBlockDataReader(FileName=[assembly])
rig = XMLUnstructuredGridReader(FileName=[os.path.join(VTK, 'rigid_blades.vtu')])
asm_d, rig_d = Show(asm, view), Show(rig, view)
for d in (asm_d, rig_d):
    d.ColorArrayName = ['POINTS', '']
    d.Specular, d.SpecularPower = 0.25, 40.0
lut = GetColorTransferFunction('failure_index_nodes')
lut.ColorSpace = 'RGB'
lut.AutomaticRescaleRangeMode = 'Never'
labels = {}
for name in DESIGNS:
    blade = XMLUnstructuredGridReader(FileName=[os.path.join(VTK, f'blade_{name}.vtu')])
    warp = WarpByVector(Input=blade)
    warp.Vectors = ['POINTS', 'displacement']
    warp.ScaleFactor = 1.0                                   # the true deflection
    bd = Show(warp, view)
    ColorBy(bd, ('POINTS', 'failure_index_nodes'))
    bd.SetScalarBarVisibility(view, False)
    bd.Specular, bd.SpecularPower = 0.15, 40.0
    bd.Ambient, bd.Diffuse = 0.45, 0.65                         # less shading, truer colours of the scale
    edges = FeatureEdges(Input=ExtractSurface(Input=warp))       # the box's edges and the steps of the strips
    edges.BoundaryEdges, edges.FeatureEdges, edges.NonManifoldEdges, edges.ManifoldEdges = 0, 1, 0, 0
    edges.FeatureAngle = 30.0
    ed = Show(edges, view)
    ed.ColorArrayName = ['POINTS', '']
    ed.LineWidth = 1.0
    for mode in ('light', 'dark'):
        points = []
        for b, col in enumerate(RAMPS[mode] + [CRITICAL]):
            points += [b / 7.0] + rgb(col) + [(b + 1) / 7.0 - 1e-6] + rgb(col)
        lut.RGBPoints = points
        lut.RescaleTransferFunction(0.0, 8.0 / 7.0)
        asm_d.DiffuseColor = asm_d.AmbientColor = rgb(GRAY[mode][0])
        rig_d.DiffuseColor = rig_d.AmbientColor = rgb(GRAY[mode][1])
        ed.DiffuseColor = ed.AmbientColor = rgb('#55585d' if mode == 'light' else '#8f9396')
        for vname, vw in VIEWS.items():
            view.ViewSize = list(vw['size'])
            view.CameraFocalPoint = list(vw['focal'])
            view.CameraPosition = list(vw['position'])
            view.CameraViewUp = [0.0, 0.0, 1.0]
            view.CameraViewAngle = vw['angle']
            view.CameraParallelProjection = 0
            Render(view)
            SaveScreenshot(os.path.join(OUT, f'rotor_{name}_{vname}_{mode}.png'), view, ImageResolution=list(vw['size']),
                           TransparentBackground=1)
            if mode == 'light':
                ren = view.GetRenderer()
                coord = vtkCoordinate()
                coord.SetCoordinateSystemToWorld()
                W, H = vw['size']

                def at(p):
                    coord.SetValue(*p)
                    x, y = coord.GetComputedDoubleDisplayValue(ren)
                    return [round(x, 1), round(H - y, 1)]                      # pixels from the top left
                c_root = report['blades'][name]
                labels[f'{name}_{vname}'] = dict(
                    tip0=at(c_root['tip']), tip90=at((0.0, 2.0, 0.9)), tip180=at((-2.0, 0.0, 0.9)),
                    tip270=at((0.0, -2.0, 0.9)), hub=at((0.0, 0.0, 1.0)), root=at(c_root['root']),
                    r08=at((0.80, 0.0, 0.9)), b0_mid=at((1.30, 0.0, 0.9)), b90_mid=at((0.0, 1.0, 0.9)),
                    b180_mid=at((-1.2, 0.0, 0.9)), b270_mid=at((0.0, -1.2, 0.9)), b90_near=at((0.0, 0.62, 0.9)))
    if name == 'physical':                                     # a state for ParaView's window, the light scale, the full view
        points = []
        for b, col in enumerate(RAMPS['light'] + [CRITICAL]):
            points += [b / 7.0] + rgb(col) + [(b + 1) / 7.0 - 1e-6] + rgb(col)
        lut.RGBPoints = points
        lut.RescaleTransferFunction(0.0, 8.0 / 7.0)
        asm_d.DiffuseColor = asm_d.AmbientColor = rgb(GRAY['light'][0])
        rig_d.DiffuseColor = rig_d.AmbientColor = rgb(GRAY['light'][1])
        bd.SetScalarBarVisibility(view, True)
        view.ViewSize = list(VIEWS['full']['size'])
        view.CameraFocalPoint, view.CameraPosition = list(VIEWS['full']['focal']), list(VIEWS['full']['position'])
        view.CameraViewUp, view.CameraViewAngle = [0.0, 0.0, 1.0], VIEWS['full']['angle']
        SaveState(os.path.join(os.path.abspath(VTK), 'rotor_physical.pvsm'))
        bd.SetScalarBarVisibility(view, False)
    Hide(warp, view)
    Hide(edges, view)
json.dump(labels, open(os.path.join(OUT, 'labels.json'), 'w'), indent=1)
print('rendered', len(DESIGNS) * 2 * len(VIEWS), 'images')

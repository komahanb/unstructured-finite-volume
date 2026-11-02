#!/usr/bin/env python3
"""
the unit cube of n cubes a side, n even, written by the gmsh python api
as msh 4.1: hexahedra on its half x < 1/2; on the other each cube six
pyramids, their apexes at its centre and their bases its faces, and on
the face x = 1 that cube's pyramid two tetrahedra, so that hexahedra,
pyramids and tetrahedra meet conformingly. its faces are the physical
surface "boundary", the cells the physical volume "cube".

    python3 hybrid.py <n> <outpath>
"""

import sys
import gmsh

n = int(sys.argv[1])
out = sys.argv[2]
assert n % 2 == 0

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.model.add("hybrid")


def vertex(i, j, k):
    """the grid's vertex (i, j, k), numbered from one"""
    return 1 + i + (n + 1) * (j + (n + 1) * k)


coordinates, tags = [], []
for k in range(n + 1):
    for j in range(n + 1):
        for i in range(n + 1):
            tags.append(vertex(i, j, k))
            coordinates += [i / n, j / n, k / n]
centre = {}
for k in range(n):
    for j in range(n):
        for i in range(n // 2, n):
            centre[(i, j, k)] = len(tags) + 1
            tags.append(len(tags) + 1)
            coordinates += [(i + 0.5) / n, (j + 0.5) / n, (k + 0.5) / n]

volume = gmsh.model.addDiscreteEntity(3)
surface = gmsh.model.addDiscreteEntity(2, -1, [])
gmsh.model.mesh.addNodes(3, volume, tags, coordinates)

hexahedra, pyramids, tetrahedra, quadrangles, triangles = [], [], [], [], []
for k in range(n):
    for j in range(n):
        for i in range(n):
            v = lambda a, b, c: vertex(i + a, j + b, k + c)
            # the cube's faces, each counterclockwise seen from outside
            faces = {'x-': [v(0, 0, 0), v(0, 0, 1), v(0, 1, 1), v(0, 1, 0)],
                     'x+': [v(1, 0, 0), v(1, 1, 0), v(1, 1, 1), v(1, 0, 1)],
                     'y-': [v(0, 0, 0), v(1, 0, 0), v(1, 0, 1), v(0, 0, 1)],
                     'y+': [v(0, 1, 0), v(0, 1, 1), v(1, 1, 1), v(1, 1, 0)],
                     'z-': [v(0, 0, 0), v(0, 1, 0), v(1, 1, 0), v(1, 0, 0)],
                     'z+': [v(0, 0, 1), v(1, 0, 1), v(1, 1, 1), v(0, 1, 1)]}
            on = {'x-': i == 0, 'x+': i == n - 1, 'y-': j == 0, 'y+': j == n - 1, 'z-': k == 0, 'z+': k == n - 1}
            if i < n // 2:
                hexahedra += [v(0, 0, 0), v(1, 0, 0), v(1, 1, 0), v(0, 1, 0),
                              v(0, 0, 1), v(1, 0, 1), v(1, 1, 1), v(0, 1, 1)]
            else:
                apex = centre[(i, j, k)]
                for name, f in faces.items():
                    if name == 'x+' and on[name]:
                        tetrahedra += [f[0], f[1], f[2], apex, f[0], f[2], f[3], apex]
                    else:
                        # the base seen from the apex counterclockwise
                        pyramids += [f[0], f[3], f[2], f[1], apex]
            for name, f in faces.items():
                if not on[name]:
                    continue
                if name == 'x+' and i >= n // 2:
                    triangles += [f[0], f[1], f[2], f[0], f[2], f[3]]
                else:
                    quadrangles += f

gmsh.model.mesh.addElementsByType(volume, 5, [], hexahedra)
gmsh.model.mesh.addElementsByType(volume, 7, [], pyramids)
gmsh.model.mesh.addElementsByType(volume, 4, [], tetrahedra)
gmsh.model.mesh.addElementsByType(surface, 3, [], quadrangles)
gmsh.model.mesh.addElementsByType(surface, 2, [], triangles)
gmsh.model.setPhysicalName(2, gmsh.model.addPhysicalGroup(2, [surface]), "boundary")
gmsh.model.setPhysicalName(3, gmsh.model.addPhysicalGroup(3, [volume]), "cube")
gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
gmsh.write(out)
gmsh.finalize()

#!/bin/bash
# build the library, the element suite and its four programs; make the
# meshes by gmsh from the square of graph-scheme, from mixed.geo and
# from periodic.geo, by hybrid.py through gmsh's python api, and the
# periodic cube by box_3d.py of the Taylor-Green vortex; run the laws,
# then the laws of the second order on the new bases, the heat
# equation and the elastic solid, then the laws of the fourth order,
# the clamped beam and plate and the elastic plate, by splines and by
# the Hermite cubic, then the law of the sixth order by splines and by
# triangles, then the laws of flow and of periodic regions, then the
# naming law.
set -e

here="$(cd "$(dirname "$0")" && pwd)"

if [ "${UFVM_SKIP_LIBRARY_BUILD:-0}" != 1 ]; then
    ( cd "$here/../.." && ./build.sh >/dev/null )
fi

make -C "$here" clean >/dev/null 2>&1 || true
make -C "$here" >/dev/null

cd "$here"
for n in 4 8 16; do
    gmsh -2 "$here/../graph-scheme/square.geo" -setnumber n $n -setnumber quadrangles 1 -o square_q$n.msh > /dev/null
    gmsh -2 "$here/../graph-scheme/square.geo" -setnumber n $n -setnumber quadrangles 0 -o square_t$n.msh > /dev/null
    gmsh -2 "$here/mixed.geo" -setnumber n $n -o mixed_s$n.msh > /dev/null
done
for n in 32 64; do
    gmsh -2 "$here/../graph-scheme/square.geo" -setnumber n $n -setnumber quadrangles 1 -o square_q$n.msh > /dev/null
done
gmsh -2 "$here/../graph-scheme/square.geo" -setnumber n 2 -setnumber quadrangles 0 -o square_t2.msh > /dev/null
for n in 2 4; do
    gmsh -3 "$here/mixed.geo" -setnumber n $n -setnumber solid 1 -o mixed_c$n.msh > /dev/null
    python3 "$here/hybrid.py" $n hybrid_$n.msh
done
for n in 8 16 32; do
    gmsh -2 "$here/periodic.geo" -setnumber n $n -o periodic_$n.msh > /dev/null
done
for n in 4 8; do
    python3 "$here/../../physics/taylor_green/box_3d.py" $n 6.283185307179586 box_3d_$n.msh > /dev/null
done
./run
./run_second
./run_fourth
./run_sixth
./run_flow

bash "$here/../../check_naming.sh" "$here/../.."

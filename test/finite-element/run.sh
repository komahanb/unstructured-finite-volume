#!/bin/bash
# build the library, the element suite and its three programs; make the
# meshes by gmsh from the square of graph-scheme, from mixed.geo and
# from periodic.geo, and by hybrid.py through gmsh's python api;
# run the laws, then the heat equation on the new bases, then the
# clamped beam and plate by splines and by the Hermite cubic, then the
# law of the sixth order by splines, then the naming law.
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
for n in 2 4; do
    gmsh -3 "$here/mixed.geo" -setnumber n $n -setnumber solid 1 -o mixed_c$n.msh > /dev/null
    python3 "$here/hybrid.py" $n hybrid_$n.msh
done
for n in 16 32; do
    gmsh -2 "$here/periodic.geo" -setnumber n $n -o periodic_$n.msh > /dev/null
done
./run
./run_transient
./run_fourth
./run_sixth

bash "$here/../../check_naming.sh" "$here/../.."

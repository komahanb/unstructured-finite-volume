#!/bin/bash
# build the library, the element suite and its two programs; run the
# laws, then the heat equation on the new bases, its meshes made by
# gmsh from the square of graph-scheme and from mixed.geo, then the
# clamped beam and plate by splines and by the Hermite cubic, then the
# naming law.
set -e

here="$(cd "$(dirname "$0")" && pwd)"

if [ "${UFVM_SKIP_LIBRARY_BUILD:-0}" != 1 ]; then
    ( cd "$here/../.." && ./build.sh >/dev/null )
fi

make -C "$here" clean >/dev/null 2>&1 || true
make -C "$here" >/dev/null

cd "$here" && ./run

for n in 4 8; do
    gmsh -2 "$here/../graph-scheme/square.geo" -setnumber n $n -setnumber quadrangles 1 -o square_q$n.msh > /dev/null
    gmsh -2 "$here/../graph-scheme/square.geo" -setnumber n $n -setnumber quadrangles 0 -o square_t$n.msh > /dev/null
    gmsh -2 "$here/mixed.geo" -setnumber n $n -o mixed_s$n.msh > /dev/null
done
for n in 2 4; do
    gmsh -3 "$here/mixed.geo" -setnumber n $n -setnumber solid 1 -o mixed_c$n.msh > /dev/null
done
./run_transient
./run_fourth

bash "$here/../../check_naming.sh" "$here/../.."

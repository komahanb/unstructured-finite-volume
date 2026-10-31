#!/bin/bash
# Build and run the programs of the engineering layer:
#
#   whirl_tower   the rotor head with four blades on a whirl tower, a
#                 revolution at 109.12 rad/s: the record of its
#                 monitors against the tower's ratings, each row with
#                 its certificate
#
#     run.sh      on one process
set -e

dir="$(cd "$(dirname "$0")" && pwd)"

if [ "${UFVM_SKIP_LIBRARY_BUILD:-0}" != 1 ]; then
    ( cd "$dir/.." && ./build.sh >/dev/null )
fi
make -C "$dir" clean >/dev/null 2>&1 || true
make -C "$dir" >/dev/null

cd "$dir"
echo "== whirl_tower"
./whirl_tower

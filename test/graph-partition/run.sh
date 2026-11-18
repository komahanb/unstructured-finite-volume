#!/bin/bash
# Build the library and the partition-law suite, then run the laws.
set -e

suite_dir="$(cd "$(dirname "$0")" && pwd)"

if [ "${UFVM_SKIP_LIBRARY_BUILD:-0}" != 1 ]; then
    ( cd "$suite_dir/../.." && ./build.sh >/dev/null )
fi

make -C "$suite_dir" clean >/dev/null 2>&1 || true
make -C "$suite_dir" >/dev/null

cd "$suite_dir" && ./run

declare -A expected=(
  [smaller-whole]="many_to_one: a source has no image among 1..to"
  [whole-vertex-count]="every global vertex index must belong to the whole carrier"
  [whole-edge-count]="every global edge index must belong to the whole carrier"
  [part-count]="many_to_one: the image map is not of every source"
  [out-of-range-full]="many_to_one: a source has no image among 1..to"
  [field-count]="assembly: the field is not on the parts of the connectivity"
)
for mode in smaller-whole whole-vertex-count whole-edge-count \
            part-count out-of-range-full field-count; do
  if output=$(./refusal "$mode" 2>&1); then
    echo "FAIL: $mode was accepted"
    exit 1
  fi
  case "$output" in
    *"${expected[$mode]}"*) echo "PASS: $mode refused" ;;
    *) echo "FAIL: $mode failed for another reason"; echo "$output"; exit 1 ;;
  esac
done

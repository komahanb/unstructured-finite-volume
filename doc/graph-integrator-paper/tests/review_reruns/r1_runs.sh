#!/bin/bash
# r1_runs.sh: R1, the Van der Pol oscillator under the pool's two rankings, into r1/<case>_<stability term>_<ranking>_<tol>.
#   z10   van_der_pol_stiff 10 20 401 bdf2 1e-6 adaptive 1 <yes|no> <ranking> <tol>: Figs. 13, 14 and Table 7
#   z1    van_der_pol 11 2 0 1 0.5 <tol> <ranking>: its design (g), Fig. 12 and the 57-solution design
# at Newton's tolerance of the paper (1e-12 at z = 10, 1e-13 at z = 1) and at 1e-14. BIN names the programs' folder.
set -u
here=$(cd "$(dirname "$0")" && pwd)
: "${BIN:?BIN names the folder of van_der_pol and van_der_pol_stiff}"
run() {  # name command...
  local d=$here/r1/$1; shift
  mkdir -p "$d" && cd "$d" || exit 1
  echo "binary: $1 md5 $(md5sum "$1" | cut -d' ' -f1)" > provenance.txt
  echo "command: $*" >> provenance.txt
  /usr/bin/time -f "exit %x, %e s" -o time.log "$@" > run.log 2>&1
}
for ranking in accuracy lagrangian; do
  for stable in no yes; do
    for tol in 1e-12 1e-14; do
      run z10_${stable}_${ranking}_${tol} $BIN/van_der_pol_stiff 10 20 401 bdf2 1e-6 adaptive 1 $stable $ranking $tol &
    done
  done
  wait
  for tol in 1e-13 1e-14; do
    run z1_no_${ranking}_${tol} $BIN/van_der_pol 11 2 0 1 0.5 $tol $ranking &
  done
  wait
done
echo "r1 runs done"

#!/bin/bash
# Build the library and run the programs of this suite: the studies,
# the audits and the derivations of schemes; the problems they read
# are stated in physics/.
#
#   dirk_coefficients    the two-stage third-order SDIRK tableau as the
#                        zero of a continuous_residual on a point
#                        manifold; W11 = h (3 + sqrt 3)/6 = 0.078867...
#   van_der_pol_continuous_adjoint
#                        the continuous adjoint of the oscillator,
#                        formed as the stationarity of the Lagrangian
#                        density and solved with the state as one
#                        two-point block, against the discrete adjoint
#   pairing_and_stationarity
#                        the pairing lambda * r, the integral over the
#                        residual's manifold, and the stationarity of a
#                        Lagrangian as inverse arrows: the four laws on
#                        the jets, the Green formula at order 2, and the
#                        discrete multiplier, returned over the measure
#                        of its row, the field lambda at order 2 on
#                        graded instants
#   march_estimates      the restart law: a solution given back with its
#                        values at the nodes (node_value) is met by
#                        every block within one Newton step under
#                        dirk(2), dirk(3) and dirk(4); without them, or
#                        from the rest, one step does not meet it; a
#                        continued march refuses them, loudly. The
#                        predictor law: a continued march predicted by
#                        itself, or two masses by their centre (a
#                        restriction), is met by one step a block, and
#                        the masses by their centre alone, prolonged
#                        from it (a prolongation); a field without one
#                        source refuses, loudly; two steps meet the
#                        masses to a tolerance relative to the start
#                        the history would have given; and GMRES along
#                        the two-grid cycle the prolongations' derivatives
#                        span reaches the march's solution
#   bdf_blend            bdf(p) and bdf(p + 1) blended by the weights
#                        that cancel the leading term of their
#                        dissipation (cancelling=DISSIPATION): the
#                        blend of bdf(2) and bdf(3) loses less than a
#                        hundredth of the energy bdf(2) loses on an
#                        oscillator; that of bdf(4) and bdf(5) gains, a
#                        tenth of that; the weights 1/2, 1/2 and 1/3,
#                        2/3; order two; a blend that leaves a family a
#                        weight of zero, or is not one, refuses, loudly
#   van_der_pol_study    the Van der Pol case of the graph time
#                        integrators paper: its Table 4 to degree four
#                        at h = 0.02, and its three-window chain
#   van_der_pol_design_audit
#                        the expansion along the design audited on two
#                        design coordinates, the initial velocity and
#                        the objective reading them: the derivatives of
#                        J by the expansion of the state against the
#                        adjoint's along nu, mu and nu + mu, the mixed
#                        derivative read from both rows of the Hessian
#                        and by polarization, and the same laws as one
#                        residual, its state and energy the same and no
#                        multiplier returned; the design read back by
#                        name, and the oscillator from u_t and u_tt read
#                        by name at every instant, 4.7e-13, Newton's
#                        tolerance; every other difference is rounding,
#                        1.4e-14 at most, and the program stops above
#                        1e-10
#   euler_bernoulli_beam_grid
#                        the points of the beamline graded by one design
#                        coordinate s, moved by Newton on the sum of the
#                        squares of the estimate's contributions: s =
#                        0.372, the error of J 2.34e-2 to -7.4e-4
#   heat_conduction_study
#                        the heat equation by Lagrange elements of
#                        degree one on the unit square, of quadrangles
#                        and of triangles, and on the unit cube, of
#                        hexahedra and of tetrahedra: the error in L2
#                        over the manifold, of order 2
#   run                  the same tableau on the expression and the
#                        residual_operator directly
#
set -e

suite_dir="$(cd "$(dirname "$0")" && pwd)"

if [ "${UFVM_SKIP_LIBRARY_BUILD:-0}" != 1 ]; then
    ( cd "$suite_dir/../.." && ./build.sh >/dev/null )
fi

make -C "$suite_dir" clean >/dev/null 2>&1 || true
make -C "$suite_dir" >/dev/null

cd "$suite_dir"
echo "== dirk_coefficients"
./dirk_coefficients
echo "== van_der_pol_continuous_adjoint"
./van_der_pol_continuous_adjoint
echo "== pairing_and_stationarity"
./pairing_and_stationarity
echo "== march_estimates"
./march_estimates
if ./march_estimates continued > refusal.out 2>&1; then echo " FAIL : 'continued' accepted the values at the nodes"; exit 1; fi
grep -q "a march that is not continued" refusal.out && echo " PASS : 'continued' with values at the nodes is refused, loudly" \
    || { cat refusal.out; exit 1; }
declare -A source_reason=([unrestricted]="no restriction states it" [twice]="one source a field" \
    [prolonged]="one source a field")
for case in unrestricted twice prolonged; do
    if ./march_estimates "$case" > refusal.out 2>&1; then echo " FAIL : '$case' accepted"; exit 1; fi
    grep -q "${source_reason[$case]}" refusal.out && echo " PASS : a predictor's field '$case' is refused, loudly" \
        || { cat refusal.out; exit 1; }
done
rm -f refusal.out
# the rate a monitor prints at the last iterate of each block is the
# rate of its field recomputed from the solution
./march_estimates monitored > monitored.out 2>&1
awk '/rate of the energy/ {last = $2; seen = 1} /^block/ {if (seen) print last; seen = 0} END {if (seen) print last}' \
    monitored.out > followed.out
awk '/^recomputed rate/ {print $3}' monitored.out > recomputed.out
if [ -s followed.out ] && [ "$(wc -l < followed.out)" = "$(wc -l < recomputed.out)" ] && \
   paste followed.out recomputed.out | awk '{d = $1 - $2; if (d < 0) d = -d; s = ($2 < 0 ? -$2 : $2); \
       if (d > 1.0e-9 * (s > 1 ? s : 1)) exit 1}'; then
    echo " PASS : the rate a monitor follows at each block's last iterate is its field's rate from the solution"
else
    cat monitored.out; echo " FAIL : a monitor's rate departs from its field's rate"; exit 1
fi
rm -f monitored.out followed.out recomputed.out
echo "== bdf_blend"
./bdf_blend
declare -A blend_reason=([weights]="sum to one" [adams]="a blend is of BDF families" [odd]="a weight of zero" [dispersion]="a weight of zero")
for case in weights adams odd dispersion; do
    if ./bdf_blend "$case" > refusal.out 2>&1; then echo " FAIL : '$case' accepted"; exit 1; fi
    grep -q "${blend_reason[$case]}" refusal.out && echo " PASS : '$case' blend is refused, loudly" || { cat refusal.out; exit 1; }
done
rm -f refusal.out
echo "== van_der_pol_study"
./van_der_pol_study
echo "== van_der_pol_design_audit"
./van_der_pol_design_audit
echo "== euler_bernoulli_beam_grid"
./euler_bernoulli_beam_grid
echo "== heat_conduction_study"
for m in square_q8.msh square_t8.msh cube_h4.msh cube_t4.msh; do
    ./heat_conduction_study $m
done
echo "== run"
./run

# Prepared numerical execution

## Nomenclature

| Symbol | Meaning in this code |
| --- | --- |
| `q` | state: the tuple of components a point stores, `q(0:)` |
| `x` | space coordinates |
| `t` | time |
| `z` | design values at a point, `z(1:designs)` |
| `y` | stochastic variables, when present in the declared domain |
| `R` | residual; `R_j(q, z, position)` is local residual (output) `j` of one point |
| `G` | functional |

`position` is the coordinate tuple of a point. It can hold space, time and
stochastic coordinates, in the order the law's domain names them, so it keeps
that name; it is not written `x`.

The gradient of an output is its local partial `dR_j/dq` in the tuple of
one point. The Newton Jacobian `J = dR/dQ` of a discretization, in all
its unknowns `Q`, is assembled from these local partials by
`residual_operator`. Sharing work between local residuals does not
change that assembly.

Three kinds of weight are kept apart:

- the reverse weights `d(output)/d(vertex)` in `execution_workspace`
  belong to one evaluation of one plan;
- the multipliers of a Lagrangian rule pair with its stated constraints.
  Their interpretation depends on that rule; they are not automatically
  physical reaction forces or system adjoints. An output may be the
  partial of the rule in one such multiplier (its varied multiplier),
  with these formal multiplier leaves evaluated at zero;
- the adjoints of a discretized system are formed by solvers, not here.

The older expression interfaces (`value_on`, `value_into`,
`gradient_at`, `at_instant`) keep their existing argument name `nu` for
the design. That `nu` is the design `z` of `operation_execution`.

## Plans, backends and workspaces

`operation_execution` keeps three things apart: an immutable numerical
plan, the backend that runs it, and mutable workspace. The CPU backend
uses the forward, reverse and derivative-term kernels extracted from
`operation_expression`. Scalar evaluation and evaluation of several
outputs go through the same three sweeps. Other backends can extend
`execution_backend` and inspect a plan through `vertices()`,
`num_outputs()`, `output(i)`, `varied_multiplier(i)` and its input
dimensions. Device runtimes may be impure; the CPU implementation is
pure.

An expression's `execution()` returns a prepared plan with one output.
Its `prepare_execution()` caches that plan without changing argument
identities or the symbolic tree. Changing the expression's domain throws
away its cached plan.

## Several outputs on one tuple

`execution_plan(plans)` composes plans over the same tuple `(q, z,
position)`. Identical ordered vertices are interned once. Constants are
compared by their bit patterns, so signed zero is kept, and nothing is
reassociated or commuted. Outputs stay in the order given. They may be
duplicates, constants, inputs, or vertices inside another output's
ancestry. Each output keeps its varied multiplier. The caller decides
what the tuple means. Composition refuses plans with different component
counts and takes the largest design count. A plan with one output is the
scalar case. `output()` and `varied_multiplier()` default to output 1.
The scalar `evaluate`, `gradient` and `terms` methods give output 1.

Preparation computes each distinct output vertex's ancestry once, in an
evaluation order. Execution then works only on those ancestries:

- `evaluate_outputs(plan, q, z, workspace, output_values, position,
  selected)` computes the selected outputs. Outputs without a varied
  multiplier share one forward pass. Outputs that vary multiplier `k`
  share one pass that also carries the partials in `lambda_k`. When
  every output is selected and none is varied, a precomputed union is
  used. An output that is not selected keeps its entry, and no vertex
  outside the selected ancestries is evaluated. So a law that is masked
  out (for example `log` outside its support) is never evaluated on the
  new inputs.
- `gradient_of_output(plan, o, workspace, value, state_gradient,
  design_gradient, position_gradient)` runs one reverse pass over output
  `o`'s ancestry only. It uses the inputs recorded by the last
  `evaluate_outputs` on that workspace with that plan; a copy of a plan
  counts as the same plan, through its `token_identity` token. It
  refuses a different plan (including another plan of the same size), a
  workspace whose forward storage a later scalar call has overwritten,
  and an output that was not selected. The write is sparse:
  `state_gradient(c)` is overwritten for each state component `c` the
  ancestry reads, and every other entry is left as it was. A caller that
  reads the whole array must set it to zero first. `residual_operator`
  zeroes and reads exactly the components each rule reads. The design
  and position partials are written whole.
- `terms_of_outputs(plan, q, z, workspace, results, position,
  selected)` returns `util_derivative_terms` results for each selected
  output. Outputs are grouped by varied multiplier in the same way.

All three methods are deferred on `execution_backend` and implemented by
`cpu_backend`.

## Workspace

A workspace belongs to one execution context and records its last
evaluation; each concurrent caller needs its own. It grows to the
largest plan and derivative direction count it has served, and it can
be reused for smaller plans.

## Cache lifetime in the residual

`stationarities` prepares the rules. `shared_execution(laws)` composes
them into one plan with output `j` = law `j`. The discretization forms
both once, next to `rule_laws` (`rule_execution`), and passes them to
the constructor of each time block. Parts and restrictions copy the
plan without re-interning it. A constructor called without a plan
composes one from its laws.

Point residual values, point Jacobian rows, projected site values and
projected element matrices evaluate every active rule at a point or
site with one forward pass, followed by one reverse pass per active
rule. Fixed rows and points where the rules are not stated are left out
of the Jacobian selection. Test functions that vanish at a site are
left out of the projected selection. Gathers, support masks, fixed and
prescribed rows, projection, tying, stencils and sparse assembly
determine rows and columns exactly as before. Sharing never merges
equations.

## Running the checks

Build the library, then run `./run.sh` (or `make && ./run`) in this
directory. The propositions check:

- analytic polynomial values and derivatives up to fourth order;
- reverse accumulation through shared operands;
- forward and transpose solves;
- elementary functions and multiplier stationarity;
- workspace reuse, domain invalidation and the existing
  operation/linearization interfaces;
- for several outputs on one tuple: analytic values and local partials
  in `q`, `z` and the position, Jacobian actions, duality and solves,
  Hessian contractions and mixed third and fourth derivatives against
  the scalar plans, changed inputs, stationarities in two multipliers
  beside a plain value output, selection masks and domains, an all-true
  selection, scalar-call interleaving, workspace reuse, signed zeros
  and changed tuple layouts.

The refusal cases in `run.sh` also check that a gradient is refused
after a scalar call on the same workspace, for a different plan of the
same size, and for an output that was not selected.

## Execution Lagrangian

`operation_execution_lagrangian` states computation and storage decisions on
an existing `execution_plan`. It uses the expression evaluator and derivative
kernels already used by the physical residuals. Hardware costs are inputs;
the default objective counts instructions and does not predict seconds.

For item `v` at execution event `k`, `c` computes, `h` denotes residence before
the event, and `d` discards after the event. The laws are

```
h(v,k+1) - h(v,k) - c(v,k) + d(v,k) = 0
c(v,k) - h(a,k) <= 0                 for each operand a of v
c(v,k) + h(v,k) - 1 <= 0
d(v,k) - h(v,k) <= 0
sum_v c(v,k) - 1 <= 0
reserved + sum_v m(v)*h(v,k) + sum_v (m(v)+scratch(v))*c(v,k) - M <= 0
```

Initial availability, reserved capacity before any event, final output demand
and every box bound are also laws.
Computation, residence and discard are binary for executable schedules.
The smooth evaluation and KKT interfaces describe their continuous
relaxation. Equality multipliers are unrestricted; inequality multipliers
are nonnegative and complementary to their inequalities. A stationary
relaxation is not a certificate of a globally optimal integer schedule.

The objective adds preparation, computation, operand reads and output writes
in one caller-declared cost unit. When capacity is unspecified, the model
derives the nonbinding bound `reserved + sum(m) + max(scratch)` from
`h+c <= 1` and serial execution; this also keeps derivatives finite.
Retaining a value has no artificial running
charge: the memory constraint and its multiplier express its cost. A
zero-size output-write token denotes completion of a write into reserved
output storage, whose memory must be supplied in `reserved`. This is logical
live memory; unused backend workspace and allocator capacity are not inferred
from the plan, and the reported peak is not process RSS.

The same vertex evaluated under different varied-multiplier contexts denotes
different numerical values. Those values cannot be reused across contexts.
Each model describes one invocation with fixed input values; it does not
permit carrying a numerical value into a changed input epoch. Selected
outputs retain their own domain restrictions.

`shared_execution` obtains a certified compute-once schedule during
preparation. With nonnegative instruction costs, each demanded ancestor
must be computed at least once. If the audited compute-once schedule fits
storage, it attains that lower bound and is optimal for this fixed graph.
This closed form uses no time expansion and requires no external solver.
The reference CPU sweep computes the same demanded items once, retaining
its forward values for reverse differentiation.

For bounded problems that need recomputation, `gamma%optimum()` obtains a
sparse LP/MILP from the existing local expression densities, solves its
relaxation and integer program, and audits the returned schedule. It reports
status, incumbent, lower bound, gap, and relaxation multipliers separately.
`EXEC_RETAIN_ALL` tightens the final residence bounds for every intermediate;
its solver multipliers certify that tightened program. `gamma%kkt` directly
checks the original residual-retention formulation. Unsupported size, absent
solver and exhausted time do not establish infeasibility.

`gamma%execute(plan, schedule, q, z, values, position, report)` executes
exactly the audited computes and discards using `cpu_values`. It preserves
separate varied-multiplier contexts and output-write tokens. This reference
executor allocates full workspaces per context: the logical memory law does
not bound allocated storage or RSS. `execution_costs%per_vertex` accepts
backend estimates in an explicitly declared unit; preparation remains a
separate term in that same unit.

The execution propositions run with the existing graph-execution suite:

```
bash test/graph-execution/run.sh
```

Full-run performance must include physics construction, plan preparation,
model construction, schedule verification, the march and output. Report
paired uninstrumented runs separately from instrumented phase measurements.
A smaller operation count is not itself a runtime speedup.


## Derivatives as ordinary execution graphs

`execution_linearization(plan)` lowers supported multiplier stationarities
to ordinary tangent vertices and expresses local edge partials with the
existing instructions. A mutable `linearization_workspace` holds values for
one input epoch. `evaluate`, `gradient`, `forward_action` and
`transpose_action` preserve selection and argument identities. Singular
partial domains fall back to the reference CPU kernel for that output and
evaluation; a numerical zero never removes graph incidence. The guards cover
zero, subnormal and non-finite guard values, not every finite partial that
can overflow. The emitted derivative graphs require their derivative domains.

`emitted_jacobian` exposes a selected sparse Jacobian as another ordinary
plan. Existing Taylor kernels then differentiate it further. Emission is
intended for bounded demands; emitting a whole large Jacobian may expand its
arithmetic substantially. An emitted derivative plan has no runtime domain
guards of its own, so the caller must supply inputs in its derivative domain.

## Automatic forward/reverse accumulation

`accumulation_partition(lin%extended_plan(), selected)` finds a minimum cut
on the expression incidence, independently of physical parts. Let `rho(v)`
select the reverse side and `beta(v)` select its union with its input
boundary. For each operand `p` of consumer `v`, the laws are

```
rho(p) <= rho(v)
rho(v) <= beta(v)
rho(v) <= beta(p)
beta(root) = 1                     for every demanded output root
0 <= rho, beta <= 1
```

The forward side is closed under operands. Its sparse tangents are computed
once; each reverse output sweep stops at the boundary and combines its
weights with those tangents. Paths wholly on the reverse side accumulate
directly into input leaves. This is a regrouping of the chain rule, retaining
all couplings; it need not preserve the original floating-point grouping.

With `i(v)` distinct state inputs and `u(v)` demanded outputs reaching `v`,
the cost coefficients count structural edge visits and leaf accumulations:

```
C_f(v) = sum over operand slots p of i(p)
C_r(v) = (operand slots + state-leaf indicator) * u(v)
C_b(v) = i(v) * u(v)
G = sum_v C_f(v)*(1-rho(v)) + C_r(v)*rho(v) + C_b(v)*(beta(v)-rho(v))
```

Its Lagrangian pairs every inequality with a nonnegative multiplier and each
root equality with a free multiplier, including the box bounds. This
comparison-constraint matrix is totally unimodular: the bounded relaxation
has an integral optimum. Maximum-flow/minimum-cut equality certifies the
minimum of this stated model without enumerating plans. The boundary term
uses a conservative output reachability count; `partition%costs()` reports
both its bound and the exact structural recount for the chosen cut. Neither
is elapsed time; dispatch, allocations and memory traffic also take time.

Prepare the partition once, then use:

```fortran
lin = execution_linearization(plan)
partition = accumulation_partition(lin%extended_plan(), selected)
call lin%evaluate(work, q, z, values, position, selected, partition=partition)
call lin%partition_gradient(work, partition, output, value, state_gradient)
```

The partitioned interface currently returns state derivatives. Design and
coordinate derivatives remain available from `lin%gradient`. A different
partition or input epoch cannot reuse stale numeric tangents.

## Optional LLVM backend and solver selection

The default build needs neither LLVM nor GLPK development packages. Optional
builds use the official library headers, without redeclaring their layouts:

```sh
make -C src -j4 install LLVM_CONFIG=/path/to/llvm-config GLPK_INCLUDE=/path/to/include
make -C physics/rotorcraft-dynamics -j4 rotorcraft_dynamics LLVM_CONFIG=/path/to/llvm-config GLPK_INCLUDE=/path/to/include
```

LLVM 15 is the supported version; another major version receives a build
diagnostic. GLPK 5 is loaded at runtime; absent headers
produce an unavailable stub and absent runtime produces an unavailable
result. Tests still exercise the closed-form certificates and CPU fallback.

`llvm_backend%prepare(plan)` compiles supported ordinary vertices with strict
floating-point operations and libm calls. It preserves input identities and
exact selection masks. Other plans, masks, unsupported instructions and
precisions use the CPU path. Higher Taylor terms use the existing kernels.
Compilation boundaries currently come from output incidence; these boundaries
are fixed, not optimized by the accumulation cut.

The backend returns LLVM target-normalised reciprocal-throughput estimates
through `instruction_costs`. These include the emitted loads/stores before
LLVM's region optimisation. They are neither measured cycles nor seconds.
The solver passes valid estimates to the forward execution cost model;
compilation time is measured separately and is never added to those estimates
in incompatible units. `llvm_evaluations()` and `llvm_fallbacks()` count
successful native calls and fallback requests over the current process.

Native programs belong to the C++ runtime. Backend copies are checked views
of one monotone handle. `close` (also called by `prepare`) invalidates every
copy of that handle; those copies safely fall back. An in-flight call retains
its program until it completes. Call `close` explicitly to release code;
remaining programs are released on process exit. No numeric input is cached.

`UFVM_EXECUTION` is read once when shared laws are prepared:

| Value | Execution |
| --- | --- |
| `cpu` (default) | existing CPU values and reverse derivatives |
| `linearized` | shared edge partials and interpreted reverse accumulation |
| `cut` | graph-derived minimum-cut mixed forward/reverse accumulation |
| `llvm` | compiled original forward plan and existing CPU reverse derivatives |

These are explicit comparison controls. Preparation and native compilation
occur outside the time-block loop for the shared point laws, including
point manifolds without elements; blocks and restrictions copy immutable
prepared data. Copy/allocation overhead is included in full-run timings.
No alternative becomes the default merely because its operation count is
smaller. Hardware-calibrated accumulation costs and optimized compiler-region
boundaries remain separate work.

# Prepared numerical execution

`operation_execution` separates an immutable numerical plan from its
backend and from mutable workspace. The CPU backend uses the value,
reverse-gradient and derivative-term kernels extracted from
`operation_expression`. Other backends can extend `execution_backend`
and inspect a plan through `vertices()`, `output()`,
`varied_multiplier()` and its input dimensions. Device runtimes may be
impure; the CPU implementation remains pure.

An expression's `execution()` returns a prepared plan. Its
`prepare_execution()` caches that plan without changing argument
identities or the symbolic tree. Existing `value_on`, `gradient_at`,
`at_instant`, `apply` and `partial_action` remain available. A caller
evaluating several rules can use `value_into` and the optional
`workspace` argument of `gradient_at` to reuse storage.

Preparation shares identical ordered instructions within each rule.
Constants are compared by their bit patterns, including signed zero.
The plan records resolved component indices and the multiplier output
selector. Changing the expression's domain discards its cached plan.
No changing input values are cached. Each concurrent evaluation needs
its own workspace.

`stationarities` prepares the rules where the discretization already
caches them. Time blocks and restrictions copy these prepared rules;
they do not repeat structural matching. Residual and Jacobian batches
reuse one workspace. Existing support masks, gathers, projection,
stencils and sparse assembly continue to determine which rows and
columns receive each result. Sharing across separate rules is not yet
implemented.

Build the library, then run `make && ./run` in this directory. The
propositions check analytic polynomial values and derivatives through
fourth order, reverse accumulation through shared operands, forward and
transpose solves, mixed state/design derivatives, elementary functions,
multiplier stationarity, workspace reuse, domain invalidation and the
existing operation/linearization interfaces.

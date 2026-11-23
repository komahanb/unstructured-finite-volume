# Known compiler issues

## gfortran 15.2: an empty implied-do at the end of a derived-type array constructor

Found 2026-11-23, while a flight phase of one step crashed now and then.

An array constructor of a derived type that has an allocatable component, whose last item is an implied-do over an empty range, reads and frees an element that was never constructed. The run may crash, may corrupt memory silently, or may pass, depending on what the uninitialised slot holds. Nonempty ranges are unaffected, and so are types without allocatable components, such as integers, reals and `token`.

```fortran
module m
  implicit none
  type :: fam
     real, allocatable :: b(:)
  end type fam
contains
  function mk(o) result(f)
    integer, intent(in) :: o
    type(fam) :: f
    allocate(f % b(o)); f % b = 1.0
  end function mk
end module m
program p
  use m
  implicit none
  type(fam), allocatable :: s(:)
  integer :: k, n
  read *, n                               ! 2 makes the last range empty
  s = [mk(2), mk(1), (mk(2), k = 3, n)]   ! valgrind: invalid read, invalid free
  print *, size(s)
end program p
```

Compile with `gfortran-15 -g -O0`, then run `echo 2 | valgrind ./a.out` to see the invalid read and the invalid free. `echo 3` is clean.

**In this repository** the construction appears in chains of families, `chain([dirk(2), bdf(1), (bdf(2), k = 3, num_instants)], ...)`. These programs would meet it only when run with fewer instants than their chain's start-up, far below their defaults:

| Program | Default | Empty at |
|---|---|---|
| `physics/beam/euler_bernoulli_beam` | 41 instants | 7 instants or fewer |
| `physics/beam/euler_bernoulli_beam_optimization` | 21 instants | 7 instants or fewer |
| `physics/van_der_pol/van_der_pol` | 11 instants | 7 instants or fewer |
| `physics/van_der_pol/stochastic_van_der_pol` | 11 instants | 7 instants or fewer |
| `physics/van_der_pol/coupled_van_der_pol` | 11 instants | 3 instants or fewer |
| `physics/rotorcraft-dynamics/triple_pendulum` | 201 instants | 2 instants |
| `physics/rotorcraft-dynamics/triple_pendulum_sensitivity` | 101 instants | 2 instants |
| `engineering/whirl_tower` | 72 steps | 1 step |
| `physics/rotorcraft-dynamics/blade_on_hub` | 36 steps | 0 steps |

Neither of the programs the service runs is affected. `flight_dynamics` uses the safe form, and `van_der_pol_studies` builds its chain by appending.

**The safe form**, used by `flight_dynamics` since commit c0eb760: state the chain once, by its start-up and the family that follows, and fit it to the count. Since commit 0635964, `extension(n)` cuts the start-up short when n is below it.

```fortran
type(chain) :: families
families = chain([dirk(2), bdf(1), bdf(2)], from=[1, 2, 3])
... time=families % extension(num_instants) ...
```

Implied-dos over fixed ranges, such as `[(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), adams(2)]`, are never empty and are safe.

**When to revisit:** once a newer gfortran passes the reproducer above under valgrind, this note and the comment in `src/operation_family.f90` can go.

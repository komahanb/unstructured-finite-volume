#!/bin/bash
# build the ufvm library into lib/.
# the compiler is auto-detected in Makefile.in, so a bare make is sufficient -
# here, in every example and in the tests. override with `make F90=...`.
set -e

# PRECISION=quad builds the whole library at real128 into lib_quad/;
# the default is real64 into lib/.
PRECISION=${PRECISION:-double}

# OPENMP=yes compiles the library with -fopenmp; the default serial
# build treats every !$omp directive as a comment.
OPENMP=${OPENMP:-no}

# FPETRAP=no omits -ffpe-trap=invalid,overflow,underflow, whose trap mask
# every thread inherits; the default build traps.
FPETRAP=${FPETRAP:-yes}

# CLEAN=yes empties the variant's build folder first; the default build
# is incremental, compiling only the sources that changed and the users
# of a changed module interface (src/Makefile).
CLEAN=${CLEAN:-no}

# JOBS compiles that many sources at once; the default is every core.
JOBS=${JOBS:-$(nproc)}

options="PRECISION=$PRECISION OPTIMIZE=yes OPENMP=$OPENMP FPETRAP=$FPETRAP"
[ "$CLEAN" = yes ] && make -C src clean $options
make -C src -j"$JOBS" install $options

echo "library built in lib/ - now 'make' and run an example (e.g. examples/solver)"

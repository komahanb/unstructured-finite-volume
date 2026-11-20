#=====================================================================#
# THE BUILD OF A PROGRAM, shared by the programs of physics/,
# engineering/ and the suites that compile against the library. A
# Makefile states its PROGRAMS and the MODULES they link, then
# includes this file, which
#
#   - selects the library of the variant (lib/, or lib_par/ for
#     COARRAY=lib, whose link line Makefile.in supplies);
#   - brings that library up to date incrementally, under the lock of
#     src/Makefile, so that it is never cleaned from here and two
#     programs never compile it at once;
#   - compiles each object against the library and the variant, so
#     that a changed module interface or a change of variant
#     recompiles rather than relinks;
#   - links each program from its object and the MODULES.
#
# A Makefile may add rules after the include: extra prerequisites, a
# program linked otherwise, generated inputs, and CLEAN_FILES.
#=====================================================================#

ROOT := $(patsubst %/,%,$(dir $(lastword $(MAKEFILE_LIST))))
include $(ROOT)/Makefile.in

LIB     = $(ROOT)/lib
VARIANT = serial
ifeq ($(COARRAY),lib)
  LIB     = $(ROOT)/lib_par
  VARIANT = coarray
endif
F90FLAGS += -I$(LIB)/ -Wtarget-lifetime
LDFLAGS  += -L$(LIB)/ $(LIB)/libufvm.a

# A program states its problem and the library solves it, so a program
# compiles at -Og while the library keeps -O3: the rotor compiles in 151
# s rather than 965 s and marches 36 steps in the same 15.3 s, its
# output the same, since the time of a run is spent in the library
F90FLAGS := $(subst -O3,-Og,$(F90FLAGS))

.DEFAULT_GOAL := all
all: $(PROGRAMS)

$(PROGRAMS): %: %.o $(MODULES) $(LIB)/libufvm.a
	$(F90) $< $(MODULES) -o $@ $(LDFLAGS)

$(PROGRAMS:=.o): $(MODULES)

clean:
	@rm -f *.o *.mod *.smod *.so $(PROGRAMS) variant.stamp $(CLEAN_FILES)

.SUFFIXES: .f90 .o
.PHONY: all clean FORCE
FORCE:

# the variant this folder last compiled, rewritten only when it changes
variant.stamp: FORCE
	@if [ "$$(cat variant.stamp 2>/dev/null)" != "$(VARIANT)" ]; then echo $(VARIANT) > variant.stamp; fi

%.o: %.f90 $(LIB)/libufvm.a variant.stamp
	$(F90) $(F90FLAGS) -c $<

# The library of this variant, brought up to date by src/Makefile: an
# unchanged source compiles nothing and installs nothing, so the
# archive's time changes only with its contents. The flags of this make
# pass down (-n, -j) except -B, which would compile the whole library
# again; without a -j of the caller's, the library compiles on every
# core.
PASSED_FLAGS := $(subst B,,$(firstword $(MAKEFLAGS))) $(wordlist 2,$(words $(MAKEFLAGS)),$(MAKEFLAGS))

$(LIB)/libufvm.a: FORCE
	@MAKEFLAGS='$(PASSED_FLAGS)' $(MAKE) --no-print-directory -C $(ROOT)/src \
	   $(if $(filter -j%,$(MAKEFLAGS)),,-j$(shell nproc)) install COARRAY=$(COARRAY) PRECISION=$(PRECISION)

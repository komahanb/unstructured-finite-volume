include ../../Makefile.in

#=====================================================================#
# THE DEGREES OF FREEDOM OVER THE IMAGE RANKS: their distribution,
# uniform along the axis of the ranks, found by the stationarity of
# one Lagrangian. src/ is the mathematics and the computing; a
# program here states the fields, the laws, the conditions, the
# objective and the Lagrangian, and calls minimize.
#=====================================================================#

# Ufvm (-I../../lib for the .mod files; lib_par for COARRAY=lib,
# whose link line Makefile.in supplies)
LIB = ../../lib
VARIANT = serial
ifeq ($(COARRAY),lib)
  LIB = ../../lib_par
  VARIANT = coarray
endif
F90FLAGS += -I$(LIB)/ -Wtarget-lifetime
LDFLAGS += -L$(LIB)/ $(LIB)/libufvm.a

PROGRAMS = rank_distribution dynamic_balance partition_incidence partition_physics

# the program's demand, the machine's capacity, and the catalogue of
# objectives and constraints that pairs them
CATALOGUE = distribution_program.o distribution_machine.o distribution_catalogue.o distribution_inputs.o distribution_lagrangian.o

all: $(PROGRAMS)

$(PROGRAMS): %: %.o $(CATALOGUE) distribution_physics.o $(LIB)/libufvm.a
	$(F90) $< $(CATALOGUE) distribution_physics.o -o $@ $(LDFLAGS)

rank_distribution.o dynamic_balance.o partition_incidence.o partition_physics.o: $(CATALOGUE) distribution_physics.o
distribution_catalogue.o: distribution_program.o distribution_machine.o
distribution_inputs.o: distribution_catalogue.o
distribution_lagrangian.o: distribution_inputs.o
distribution_physics.o: distribution_program.o

clean:
	@rm -f *.o *.mod *.so $(PROGRAMS) variant.stamp

.SUFFIXES: .f90 .o
.PHONY: all clean FORCE

# an object depends on the library too, and on the build variant, so
# that a serial build after a coarray one recompiles rather than
# relinks the other's objects
variant.stamp: FORCE
	@if [ "$$(cat variant.stamp 2>/dev/null)" != "$(VARIANT)" ]; then echo $(VARIANT) > variant.stamp; fi

FORCE:

%.o: %.f90 $(LIB)/libufvm.a variant.stamp
	$(F90) $(F90FLAGS) -c $<

# the library depends on the sources of src
$(LIB)/libufvm.a: $(wildcard ../../src/*.f90) ../../src/OBJECTS
	$(MAKE) -C ../../src clean
	$(MAKE) -C ../../src
	$(MAKE) -C ../../src install

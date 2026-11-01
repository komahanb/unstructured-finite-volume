include ../../Makefile.in

#=====================================================================#
# Three programs: the law suite of the elements and the splines, the
# heat equation solved through the method on the new bases, and the
# clamped beam and plate, laws of the fourth order, by splines.
# -Wtarget-lifetime reports pointer targets going out of scope at
# compile time.
#=====================================================================#

# Ufvm (-I../../lib for the .mod files)
F90FLAGS += -I../../lib/ -I../../src/ -Wtarget-lifetime
LDFLAGS += -L../../lib/ ../../lib/libufvm.a

all: run run_transient run_plate

run: test.o
	$(F90) test.o -o $@ $(LDFLAGS)

run_transient: heat_elements.o
	$(F90) heat_elements.o -o $@ $(LDFLAGS)

run_plate: plate_splines.o
	$(F90) plate_splines.o -o $@ $(LDFLAGS)

clean:
	@rm -f *.o *.mod *.so run run_transient run_plate

.SUFFIXES: .f90 .o
.PHONY: all clean

%.o: %.f90
	$(F90) $(F90FLAGS) -c $<

include ../../Makefile.in

#=====================================================================#
# The partition / assembly law suite, for more than one part.
#=====================================================================#

# Ufvm (-I../../lib for the .mod files; lib_par for COARRAY=lib,
# whose link line Makefile.in supplies, run by mpiexec.mpich -np N)
LIB = ../../lib
ifeq ($(COARRAY),lib)
  LIB = ../../lib_par
endif
F90FLAGS += -I$(LIB)/
LDFLAGS += -L$(LIB)/ $(LIB)/libufvm.a

all: run refusal

run: test.o
	$(F90) test.o -o $@ $(LDFLAGS)

refusal: refusal.o
	$(F90) refusal.o -o $@ $(LDFLAGS)

clean:
	@rm -f *.o *.mod *.so run refusal

.SUFFIXES: .f90 .o
.PHONY: all clean

%.o: %.f90
	$(F90) $(F90FLAGS) -c $<

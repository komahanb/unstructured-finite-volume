include ../../Makefile.in

#=====================================================================#
# Five programs: the law suite of the elements and the splines, the
# laws of the second order, the heat equation and the elastic solid,
# solved through the methods on the new bases, the laws of the fourth
# order, the clamped beam and plate and the elastic plate, by splines,
# by the Hermite cubic and by the vertex jets on quadrangles and on
# Bell's triangles, a law of the sixth order by splines on a curved patch and
# by the vertex jets of the order four on triangles, and the laws of
# flow and of periodic regions by the finite element method.
# -Wtarget-lifetime reports pointer targets going out of scope at
# compile time.
#=====================================================================#

# Ufvm (-I../../lib for the .mod files; lib_par for COARRAY=lib,
# whose link line Makefile.in supplies)
LIB = ../../lib
ifeq ($(COARRAY),lib)
  LIB = ../../lib_par
endif
F90FLAGS += -I$(LIB)/ -Wtarget-lifetime
LDFLAGS += -L$(LIB)/ $(LIB)/libufvm.a

all: run run_second run_fourth run_sixth run_flow

# each program relinked when the library is newer
run: test.o $(LIB)/libufvm.a
	$(F90) test.o -o $@ $(LDFLAGS)

run_second: second_order.o $(LIB)/libufvm.a
	$(F90) second_order.o -o $@ $(LDFLAGS)

run_fourth: fourth_order.o $(LIB)/libufvm.a
	$(F90) fourth_order.o -o $@ $(LDFLAGS)

run_sixth: sixth_order.o $(LIB)/libufvm.a
	$(F90) sixth_order.o -o $@ $(LDFLAGS)

run_flow: flow_elements.o $(LIB)/libufvm.a
	$(F90) flow_elements.o -o $@ $(LDFLAGS)

clean:
	@rm -f *.o *.mod *.so run run_second run_fourth run_sixth run_flow

.SUFFIXES: .f90 .o
.PHONY: all clean

# each object compiled again when the library is newer, its types'
# layouts read from the library's modules
%.o: %.f90 $(LIB)/libufvm.a
	$(F90) $(F90FLAGS) -c $<

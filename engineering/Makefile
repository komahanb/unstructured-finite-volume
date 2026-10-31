include ../Makefile.in

#=====================================================================#
# ENGINEERING, applied physics: what a rotorcraft workshop measures,
# and the record each test writes (engineering_measure), over the
# physics of physics/ and the mathematics of src/. A program here
# states its article and its rig with the physics, marches them, and
# writes the record of its monitors. Nothing below imports this layer.
#=====================================================================#

# Ufvm (-I../lib for the .mod files; lib_par for COARRAY=lib, whose
# link line Makefile.in supplies)
LIB = ../lib
VARIANT = serial
ifeq ($(COARRAY),lib)
  LIB = ../lib_par
  VARIANT = coarray
endif
F90FLAGS += -I$(LIB)/ -Wtarget-lifetime
LDFLAGS += -L$(LIB)/ $(LIB)/libufvm.a

# the physics this layer uses
vpath %.f90 ../physics/rotorcraft-dynamics

MODULES  = multibody_dynamics.o engineering_measure.o
PROGRAMS = whirl_tower

all: $(PROGRAMS)

$(PROGRAMS): %: %.o $(MODULES) $(LIB)/libufvm.a
	$(F90) $< $(MODULES) -o $@ $(LDFLAGS)

$(PROGRAMS:=.o): $(MODULES)

clean:
	@rm -f *.o *.mod *.so $(PROGRAMS) variant.stamp

.SUFFIXES: .f90 .o
.PHONY: all clean FORCE

# an object depends on the library too, and on the build variant (see
# physics/rotorcraft-dynamics/Makefile)
variant.stamp: FORCE
	@if [ "$$(cat variant.stamp 2>/dev/null)" != "$(VARIANT)" ]; then echo $(VARIANT) > variant.stamp; fi

FORCE:

%.o: %.f90 $(LIB)/libufvm.a variant.stamp
	$(F90) $(F90FLAGS) -c $<

# the library depends on the sources of src: a changed source rebuilds
# and installs the library of this variant before the programs compile
# against it
$(LIB)/libufvm.a: $(wildcard ../src/*.f90) ../src/OBJECTS
	$(MAKE) -C ../src clean
	$(MAKE) -C ../src
	$(MAKE) -C ../src install

include ../Makefile.in

#=====================================================================#
# THE LIBRARY, built out of the tree and incrementally.
#
# The objects and module files of a variant stay in ../build/<variant>
# (lib, lib_par for COARRAY=lib, lib_quad for PRECISION=quad, with
# _openmp and _debug for those builds), so a
# second build compiles only what changed. Each object depends on the
# module file of every module it uses, generated from the sources by
# depend.awk; gfortran rewrites a module file only when the interface
# changes, so an edit inside a procedure recompiles one source, and an
# edit of an interface recompiles its users. A change of the compiler
# or of its flags recompiles everything. The dependencies make the
# build parallel: make -j.
#
#   make            the library of the variant, in ../build/<variant>
#   make install    the library, then its files copied to $(LIBDIR),
#                   only those that differ, so a program's objects are
#                   compiled again only when the library changed
#   make clean      the variant's build folder and $(LIBDIR) emptied
#
# Two builds of one variant take a lock in turn, so build.sh and the
# Makefile of a program never compile into the same folder at once.
#=====================================================================#

include OBJECTS

BUILD   := ../build/$(notdir $(LIBDIR))$(if $(filter yes,$(OPENMP)),_openmp)$(if $(filter yes,$(DEBUG)),_debug)
SOURCES := $(objects:.o=.f90)
NATIVE_OBJS := $(BUILD)/util_linear_program_glpk.o $(BUILD)/util_llvm_native.o
OBJS    := $(addprefix $(BUILD)/,$(objects)) $(NATIVE_OBJS)
FLAGS   := $(BUILD)/flags.stamp

.DEFAULT_GOAL := default
.PHONY: default install clean library installed FORCE
.SUFFIXES:
.DELETE_ON_ERROR:
FORCE:

# The entry points take the lock, then build under it
default install:
	@mkdir -p $(BUILD)
	@flock $(BUILD).lock $(MAKE) --no-print-directory $(if $(filter install,$@),installed,library)

library: $(BUILD)/libufvm.a $(BUILD)/libufvm.so

installed: library
	@mkdir -p $(LIBDIR)
	@for f in $(BUILD)/*.mod $(OBJS) $(BUILD)/libufvm.a $(BUILD)/libufvm.so; do \
	   cmp -s $$f $(LIBDIR)/$${f##*/} || cp -p $$f $(LIBDIR)/; done
	@echo "----------- library installed in $(LIBDIR) -----------"

$(BUILD)/libufvm.a: $(OBJS)
	@rm -f $@
	@ar rcs $@ $(OBJS)
	@echo "----------- static library: $@ -----------"

$(BUILD)/libufvm.so: $(OBJS)
	@$(F90) $(F90FLAGS) -shared -o $@ $(OBJS) $(LDFLAGS)
	@echo "----------- shared library: $@ -----------"

# The compiler and its flags, rewritten only when they change
$(FLAGS): FORCE
	@mkdir -p $(BUILD)
	@echo '$(F90) $(F90FLAGS)' | cmp -s - $@ || echo '$(F90) $(F90FLAGS)' > $@

$(BUILD)/%.o: %.f90 $(FLAGS)
	$(F90) $(F90FLAGS) -J $(BUILD) -c $< -o $@

# Native bridge options have their own stamp, so enabling a backend
# does not recompile the mathematics or change its module interfaces.
$(BUILD)/native.stamp: FORCE
	@mkdir -p $(BUILD)
	@echo '$(CC) $(CXX) $(LLVM_CPPFLAGS) $(GLPK_INCLUDE)' | cmp -s - $@ || echo '$(CC) $(CXX) $(LLVM_CPPFLAGS) $(GLPK_INCLUDE)' > $@

$(BUILD)/util_linear_program_glpk.o: util_linear_program.c $(BUILD)/native.stamp
	$(CC) -O2 -fPIC -pthread $(if $(GLPK_INCLUDE),-I$(GLPK_INCLUDE)) -c $< -o $@

$(BUILD)/util_llvm_native.o: util_llvm.cpp $(BUILD)/native.stamp
	$(CXX) -std=c++17 -O2 -fPIC -pthread $(LLVM_CPPFLAGS) -c $< -o $@

# A module file is written by its object's compile, and only when the
# interface changed; its time is what the users compare against
$(BUILD)/%.mod: $(BUILD)/%.o
	@:

$(BUILD)/depend.mk: $(SOURCES) depend.awk
	@mkdir -p $(BUILD)
	@awk -v build=$(BUILD) -f depend.awk $(SOURCES) > $@

ifneq ($(filter library installed,$(MAKECMDGOALS)),)
include $(BUILD)/depend.mk
endif

clean:
	@rm -rf $(BUILD) $(BUILD).lock
	@rm -f $(LIBDIR)/*.o $(LIBDIR)/*.mod $(LIBDIR)/*.so $(LIBDIR)/*.a *.mod *.o *.a *.so

#=====================================================================#
# THE SHELF of context templates, built beside a program of physics/:
# its catalogue, the module shelf, then the submodule of each of its
# sections, which read the catalogue's interfaces. A program's
# Makefile includes this file after its first target and lists
# $(SHELF) among its modules.
#=====================================================================#

vpath %.f90 ../shelf

SHELF = shelf.o meshes.o

meshes.o: shelf.o

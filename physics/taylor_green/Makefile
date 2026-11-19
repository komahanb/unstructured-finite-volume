#=====================================================================#
# THE TAYLOR-GREEN VORTEX on the periodic box, in two dimensions and in
# three. src/ is the mathematics and the computing; a program here
# states the fields, the laws, the conditions, the objective and the
# Lagrangian, and calls minimize.
# -Wtarget-lifetime checks pointer target lifetimes at compile time.
#=====================================================================#

MODULES  =
PROGRAMS = taylor_green_vortex taylor_green_vortex_3d
CLEAN_FILES = *.vtu gmsh.log

include ../../program.mk

box.msh: box.geo
	gmsh -2 box.geo -o box.msh > gmsh.log

box_3d.msh: box_3d.py
	python3 box_3d.py 8

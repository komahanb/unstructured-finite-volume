#=====================================================================#
# THE CANTILEVER: the material of an elastic solid in a region, found
# by the stationarity of one Lagrangian. src/ is the mathematics and
# the computing; a program here states the fields, the laws, the
# conditions, the objective and the Lagrangian, and calls minimize.
# -Wtarget-lifetime checks pointer target lifetimes at compile time.
#=====================================================================#

vpath %.f90 ../../telemetry

MODULES  = telemetry_link.o
PROGRAMS = cantilever_topology

include ../../program.mk

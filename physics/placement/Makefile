#=====================================================================#
# THE TIERS OF A PLACEMENT: a body's placement at the levels of a
# point, a rigid body and an elastic body, one expression extended,
# and the beams at the end of the prolongation; the laws of each the
# stationarity of one Lagrangian density (operation_placement,
# material_body).
#=====================================================================#

vpath %.f90 ../body

MODULES  = material_body.o elastic_hypotheses.o
PROGRAMS = placement_tiers

include ../../program.mk

elastic_hypotheses.o: material_body.o

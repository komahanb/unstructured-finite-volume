#=====================================================================#
# THE DEGREES OF FREEDOM OVER THE IMAGE RANKS: their distribution,
# uniform along the axis of the ranks, found by the stationarity of
# one Lagrangian. src/ is the mathematics and the computing; a
# program here states the fields, the laws, the conditions, the
# objective and the Lagrangian, and calls minimize.
#=====================================================================#

MODULES  = distribution_program.o distribution_machine.o distribution_catalogue.o distribution_inputs.o \
           distribution_lagrangian.o distribution_physics.o
PROGRAMS = rank_distribution dynamic_balance partition_incidence partition_physics

include ../../program.mk

# the order of the catalogue's modules
distribution_catalogue.o: distribution_program.o distribution_machine.o
distribution_inputs.o: distribution_catalogue.o
distribution_lagrangian.o: distribution_inputs.o
distribution_physics.o: distribution_program.o

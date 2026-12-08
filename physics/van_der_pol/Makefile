#=====================================================================#
# Build the Van der Pol program with the mathematics and computation
# supplied by src/. The program states the fields, required relations
# and data, then the objective and Lagrangian. Calls to minimize use
# that construction to determine motion, adjoints, sensitivities along
# the design and the design itself.
# Use -Wtarget-lifetime to check pointer target lifetimes at compile
# time.
#=====================================================================#

# van_der_pol_studies poses the studies of the paper on graph time
# integrators from a setup, which telemetry_link declares and reads
vpath %.f90 ../../telemetry

MODULES  = telemetry_link.o
PROGRAMS = van_der_pol coupled_van_der_pol van_der_pol_studies van_der_pol_schemes van_der_pol_stiff van_der_pol_cost

include ../../program.mk

#=====================================================================#
# THE FLIGHT OF A RIGID SPACECRAFT IN ORBIT whose geometry is NURBS,
# the mirror of flight-dynamics: the spacecraft (orbiting_spacecraft),
# a vehicle of rigid_vehicle, read from flight-dynamics, on the bodies
# of multibody_dynamics, read from rotorcraft-dynamics, and the setup a
# page sends through telemetry. Its program is to come; until then the
# modules alone are built.
#=====================================================================#

vpath %.f90 ../flight-dynamics ../rotorcraft-dynamics ../../telemetry

MODULES  = rigid_vehicle.o orbiting_spacecraft.o
PROGRAMS =

include ../../program.mk

all: $(MODULES)

orbiting_spacecraft.o: rigid_vehicle.o

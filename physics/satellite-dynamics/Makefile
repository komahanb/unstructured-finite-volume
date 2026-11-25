#=====================================================================#
# THE FLIGHT OF A RIGID SPACECRAFT IN ORBIT whose geometry is NURBS,
# the mirror of flight-dynamics: the spacecraft (orbiting_spacecraft),
# a vehicle of rigid_vehicle, read from flight-dynamics, on the bodies
# of multibody_dynamics, read from rotorcraft-dynamics, and the setup a
# page sends through telemetry: satellite_dynamics flies it, and
# planet_gravity checks a body in the planet's gravity against orbital
# mechanics.
#=====================================================================#

vpath %.f90 ../flight-dynamics ../rotorcraft-dynamics ../../telemetry

MODULES  = multibody_dynamics.o telemetry_link.o rigid_vehicle.o orbiting_spacecraft.o
PROGRAMS = planet_gravity satellite_dynamics

include ../../program.mk

orbiting_spacecraft.o: rigid_vehicle.o
rigid_vehicle.o: telemetry_link.o multibody_dynamics.o

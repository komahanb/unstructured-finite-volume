#=====================================================================#
# THE DYNAMICS OF A ROTORCRAFT: rigid bodies and joints stated as
# fields of time (multibody_dynamics), the triple pendulum of the
# dissertation, and the rotor. src/ is the mathematics and the
# computing; a program here states the bodies, the joints, the
# Lagrangian and calls minimize.
#=====================================================================#

# the setup a page sends to a program and the records it sends back
vpath %.f90 ../../telemetry

# the shelf of context templates
include ../shelf/shelf.mk

MODULES  = multibody_dynamics.o rotorcraft_monitors.o telemetry_link.o $(SHELF)
PROGRAMS = triple_pendulum triple_pendulum_sensitivity blade_on_hub rotorcraft_dynamics

include ../../program.mk

rotorcraft_monitors.o: multibody_dynamics.o

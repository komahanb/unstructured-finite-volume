#=====================================================================#
# THE DYNAMICS OF A ROTORCRAFT: rigid bodies and joints stated as
# fields of time (multibody_dynamics), the triple pendulum of the
# dissertation, the rotor, and the ledger of the cubic terms of its
# beams' strain energy. src/ is the mathematics and the
# computing; a program here states the bodies, the joints, the
# Lagrangian and calls minimize.
#=====================================================================#

# the setup a page sends to a program and the records it sends back
vpath %.f90 ../../telemetry

# the bodies generated from a placement
vpath %.f90 ../body

# the shelf of context templates
include ../shelf/shelf.mk

MODULES  = multibody_dynamics.o rotorcraft_monitors.o telemetry_link.o material_body.o elastic_hypotheses.o rotor_wake.o $(SHELF)
PROGRAMS = triple_pendulum triple_pendulum_sensitivity blade_on_hub rotorcraft_dynamics beam_ledger rotor_wake_inflow

include ../../program.mk

rotorcraft_monitors.o: multibody_dynamics.o
elastic_hypotheses.o: material_body.o

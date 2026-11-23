#=====================================================================#
# THE FLIGHT OF A RIGID AIRCRAFT whose geometry is NURBS: the aircraft
# (fixed_wing_aircraft) on the bodies of multibody_dynamics, read from
# rotorcraft-dynamics, and the setup a page sends through telemetry.
# A program here states the aircraft, the Lagrangian and calls
# minimize.
#=====================================================================#

vpath %.f90 ../rotorcraft-dynamics ../../telemetry

MODULES  = multibody_dynamics.o rigid_vehicle.o fixed_wing_aircraft.o telemetry_link.o
PROGRAMS = flight_dynamics

include ../../program.mk



fixed_wing_aircraft.o: rigid_vehicle.o

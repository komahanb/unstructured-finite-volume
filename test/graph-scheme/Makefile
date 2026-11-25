#=====================================================================#
# The studies, the audits and the derivations of schemes on the
# continuous/discrete residual interface; the problems they read are
# stated in physics/.
# -Wtarget-lifetime checks pointer target lifetimes at compile time.
#=====================================================================#

MODULES  =
PROGRAMS = dirk_coefficients taylor_green_study van_der_pol_continuous_adjoint pairing_and_stationarity march_estimates balanced_blend \
           van_der_pol_study van_der_pol_design_audit euler_bernoulli_beam_grid heat_conduction_study
CLEAN_FILES = run *.vtu gmsh.log

include ../../program.mk

all: square_q8.msh square_t8.msh cube_h4.msh cube_t4.msh run

run: test.o $(LIB)/libufvm.a
	$(F90) test.o -o $@ $(LDFLAGS)

square_q%.msh: square.geo
	gmsh -2 square.geo -setnumber n $* -setnumber quadrangles 1 -o $@ > gmsh.log
square_t%.msh: square.geo
	gmsh -2 square.geo -setnumber n $* -setnumber quadrangles 0 -o $@ > gmsh.log
cube_h%.msh: cube.geo
	gmsh -3 cube.geo -setnumber n $* -setnumber hexahedra 1 -o $@ > gmsh.log
cube_t%.msh: cube.geo
	gmsh -3 cube.geo -setnumber n $* -setnumber hexahedra 0 -o $@ > gmsh.log

# the periodic box of the study, meshed by gmsh from the geometry of
# the problem
box.msh: ../../physics/taylor_green/box.geo
	gmsh -2 ../../physics/taylor_green/box.geo -o box.msh > gmsh.log

include ../../Makefile.in
F90FLAGS += -I../../lib/
LDFLAGS += ../../lib/libufvm.a

all: run refusal

run: linear_rules.o prepared_execution_propositions.o execution_lagrangian_propositions.o execution_derivative_propositions.o execution_optimisation_propositions.o execution_llvm_propositions.o execution_accumulation_propositions.o execution_integration_propositions.o test.o
	$(F90) $^ -o $@ $(LDFLAGS)

refusal: linear_rules.o refusal.o
	$(F90) $^ -o $@ $(LDFLAGS)

test.o refusal.o: linear_rules.o
test.o: prepared_execution_propositions.o execution_lagrangian_propositions.o execution_derivative_propositions.o execution_optimisation_propositions.o execution_llvm_propositions.o execution_accumulation_propositions.o execution_integration_propositions.o
linear_rules.o prepared_execution_propositions.o execution_lagrangian_propositions.o execution_derivative_propositions.o execution_optimisation_propositions.o execution_llvm_propositions.o execution_accumulation_propositions.o execution_integration_propositions.o test.o refusal.o: ../../lib/libufvm.a

%.o: %.f90
	$(F90) $(F90FLAGS) -c $<

clean:
	rm -f *.o *.mod run refusal

.PHONY: all clean

# Macros
EXE = advection
F95 = gfortran
FLAGS = -g -fimplicit-none -fbounds-check -fbacktrace -ffpe-trap=zero,overflow,underflow,invalid -fdefault-real-8 -O0
#FLAGS = -fdefault-real-8 -O3

# Source and object
SRCF95 = InOut.f95 Dynamics.f95 Measure.f95 RefineTools.f95 ExactSol.f95 ApproxSol.f95 GridRefine.f95 OrderVerif.f95 Richardson.f95 main.f95

# Pattern rules
%.o: %.f95
	$(F95) $(FLAGS) -c $< -o $@

OBJF95 = $(SRCF95:.f95=.o)

# Target
$(EXE): $(OBJF95)
	$(F95) -fopenmp $(OBJF95) -o $@

.PHONY: run
run: $(EXE) plot.py
	./$(EXE)
	python3 plot.py

clean:
	rm $(OBJF95) *.mod $(EXE)

# Dependencies
main.o: InOut.o ApproxSol.o GridRefine.o OrderVerif.o Richardson.o
GridRefine.o: InOut.o ExactSol.o Measure.o RefineTools.o
ApproxSol.o: InOut.o Dynamics.o RefineTools.o
Richardson.o: InOut.o ExactSol.o RefineTools.o Measure.o Dynamics.o
OrderVerif.o: InOut.o RefineTools.o Measure.o Dynamics.o
ExactSol.o: InOut.o
RefineTools.o: InOut.o
Measure.o: InOut.o
Dynamics.o: InOut.o

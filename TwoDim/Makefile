# Macros
EXE = adv_dif_2D
F95 = gfortran
FLAGS = -g -fimplicit-none -fbounds-check -fbacktrace -ffpe-trap=zero,overflow,underflow,invalid -fdefault-real-8 -O0

# Source and object
SRCF95 = OrderVerif.f95 ApproxSol.f95 InOut.f95 Init.f95 GridLevels.f95 ExactSol.f95 Dynamics.f95 Measure.f95 main.f95

# Pattern rules
%.o: %.f95
	$(F95) $(FLAGS) -c $< -o $@

OBJF95 = $(SRCF95:.f95=.o)

# Target
$(EXE): $(OBJF95)
	$(F95) $(OBJF95) -o $@

.PHONY: run
run: $(EXE) plot.py
	   ./$(EXE)
	   python3 plot.py

clean:
	rm $(OBJF95) *.mod $(EXE) *.dat

# Dependencies
main.o: Init.o GridLevels.o ApproxSol.o OrderVerif.o
ExactSol.o: Init.o GridLevels.o
GridLevels.o: Init.o
Dynamics.o: Init.o GridLevels.o
ApproxSol.o: InOut.o ExactSol.o Dynamics.o
OrderVerif.o: InOut.o Measure.o GridLevels.o

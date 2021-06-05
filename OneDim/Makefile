# Macros
EXE = adv_dif_1D
F95 = gfortran
#FLAGS = -g -fimplicit-none -fbounds-check -fbacktrace -ffpe-trap=zero,overflow,underflow,invalid -fdefault-real-8 -llapack -O0
FLAGS = -fdefault-real-8 -llapack -O3

# Source and object
SRCF95 = Inverse.f95 InOut.f95 Dynamics.f95 Measure.f95 RefineTools.f95 CalExact.f95 Analysis.f95 CompletedRich.f95 Interpolate.f95 EstimSol.f95 ApproxSol.f95 GridRefine.f95 main.f95

# Pattern rules
%.o: %.f95
	$(F95) $(FLAGS) -c $< -o $@

OBJF95 = $(SRCF95:.f95=.o)

# Target
$(EXE): $(OBJF95)
	$(F95) $(OBJF95) -o $@ -llapack

.PHONY: run
run: $(EXE) plot.py
	./$(EXE)
	python3 plot.py

clean:
	rm $(OBJF95) *.mod $(EXE) *.dat figures/*

# Dependencies
main.o: InOut.o RefineTools.o ApproxSol.o EstimSol.o GridRefine.o Analysis.o
GridRefine.o: InOut.o CalExact.o Measure.o RefineTools.o
ApproxSol.o: InOut.o CalExact.o Dynamics.o RefineTools.o
EstimSol.o: InOut.o CalExact.o RefineTools.o CompletedRich.o
CompletedRich.o: InOut.o RefineTools.o Measure.o
Interpolate.o: InOut.o RefineTools.o Measure.o Inverse.o CalExact.o
Analysis.o: InOut.o RefineTools.o Measure.o Interpolate.o
CalExact.o: InOut.o RefineTools.o Inverse.o
RefineTools.o: InOut.o
Measure.o: InOut.o
Dynamics.o: InOut.o

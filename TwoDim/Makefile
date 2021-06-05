# Macros
EXE = adv_dif_2D
F95 = gfortran
FLAGS = -fdefault-real-8 -llapack -O3
FLAGS_DEBUG = -g -fimplicit-none -fbounds-check -fbacktrace -ffpe-trap=zero,overflow,underflow,invalid -fdefault-real-8 -llapack -O0

# Source and object
SRCF95 = ApproxSol.f95 DataStruct.f95 EstimSol.f95 ExactSol.f95 Init.f95 InOut.f95 MatInv.f95 Measure.f95 OrderVerif.f95 PrepSol.f95 main.f95

# Pattern rules
%.o: %.f95
ifeq ($(debug), 0) # i.e. make debug=0
	$(F95) $(FLAGS) -c $< -o $@
else
	$(F95) $(FLAGS_DEBUG) -c $< -o $@
endif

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
ApproxSol.o: DataStruct.o ExactSol.o
EstimSol.o: DataStruct.o MatInv.o
ExactSol.o: DataStruct.o
Init.o: DataStruct.o Measure.o
InOut.o: DataStruct.o
OrderVerif.o: DataStruct.o EstimSol.o InOut.o Measure.o
PrepSol.o: ApproxSol.o DataStruct.o InOut.o ExactSol.o
main.o: Init.o OrderVerif.o PrepSol.o

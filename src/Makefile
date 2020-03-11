################################################################################
#
# $Id$
#
# Purpose: 
#
# Description: None.
#
################################################################################

### Macros #####################################################################
SHELL= /bin/sh

BINDIR= $(HOME)/bin
EXEC= mms
FC= gfortran
ifdef DEBUG
  FFLAGS= -g -Wall -Wextra -fbounds-check
else 
  FFLAGS= -O3
endif
LDFLAGS= 
LIBS= 
LINKER=gfortran
MODEXT= mod
RIFFRAFF= *.bak *.bck *.ckp *.dSYM
RM= rm -rf
SYSTEM= $(shell uname -s)


### Source and object section ##################################################
SRCF90= ModData.f90 ModES.f90 ModGlobal.f90 ModInterfaces.f90 ModMatrixTD.f90\
  ModMS.f90 ModUserInput.f90 AllocateMemory.f90 ComputeApproxSolution.f90\
  ComputeErrorNorms.f90 ComputeExactSolution.f90 ComputeRHS.f90\
  DeallocateMemory.f90 FloatEqual.f90 GetEquationType.f90\
  InitializeApproxSolution.f90 mms.f90 SnapToPi.f90\
  WriteApproxSolution.f90 WriteExactSolution.f90

### Pattern rules ##############################################################
%.o: $.f
	$(FC) $(FFLAGS) -c $< -o $@
%.o: %.f90
	$(FC) $(FFLAGS) -c $< -o $@

OBJF77= $(SRCF77:.f=.o)
OBJF90= $(SRCF90:.f90=.o)

### Target section #############################################################
$(EXEC): $(OBJF77) $(OBJF90)
	$(LINKER) $(OBJF77) $(OBJF90) $(LDFLAGS) -o $@

.PHONY: clean install
clean:
	$(RM) $(OBJF77) $(OBJF90) *.$(MODEXT) $(EXEC) $(RIFFRAFF)
        
install: $(EXEC)
	cp $(EXEC) $(BINDIR)/$(EXEC)


### Dependencies section #######################################################
AllocateMemory.o: ModData.o ModUserInput.o
ComputeApproxSolution.o: ModData.o ModGlobal.o ModInterfaces.o ModMatrixTD.o\
  ModMS.o ModUserInput.o
ComputeErrorNorms.o: ModData.o ModGlobal.o
ComputeExactSolution.o: ModData.o ModES.o ModGlobal.o ModMS.o ModUserInput.o
ComputeRHS.o: ModGlobal.o
DeallocateMemory.o: ModData.o ModUserInput.o
GetEquationType.o: ModGlobal.o
mms.o: ModData.o ModGlobal.o ModInterfaces.o ModMatrixTD.o ModMS.o\
  ModUserInput.o AllocateMemory.o ComputeApproxSolution.o ComputeRHS.o\
  DeallocateMemory.o FloatEqual.o InitializeApproxSolution.o SnapToPi.o\
  WriteApproxSolution.o WriteExactSolution.o
InitializeApproxSolution.o: ModData.o ModGlobal.o ModES.o ModMS.o ModUserInput.o
ModGrid.o: ModData.o ModUserInput.o
ModES.o: ModGlobal.o ModUserInput.o
ModMS.o: ModGlobal.o ModUserInput.o
ModSolutions.o: ModGrid.o
ModUserInput.o: ModGlobal.o ModInterfaces.o FloatEqual.o GetEquationType.o\
  SnapToPi.o
WriteApproxSolution.o: ModData.o ModGlobal.o 
WriteExactSolution.o: ModData.o ModGlobal.o 

################################################################################
# 
# RCS Revision history:
#
# $Log$
################################################################################

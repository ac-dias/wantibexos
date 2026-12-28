# AMD AOCC 5.0.0 (flang) + AOCL 5.0.0 (BLIS, libFLAME, ScaLAPACK) + ELPA + OpenMPI (MPI+OpenMP).
#
# Copy to ../makefile.inc and build with: make -j8 main && make pp
# OpenMPI and ELPA must be built with the same flang (the Fortran .mod files
# of gfortran/ifort builds cannot be read).

AOCC ?= /opt/AMD/aocc-compiler-5.0.0
AOCL ?= /opt/AMD/aocl/aocl-linux-aocc-5.0.0/aocc
MPI_ROOT ?= /opt/programs/openmpi-aocc/4.1.8
ELPA_ROOT := /opt/programs/elpa-aocc/2026.02.002
ELPA_VERSION := 2026.02.002

FOR=$(MPI_ROOT)/bin/mpifort
OMP=-fopenmp -mcmodel=large

ELPA_FCFLAGS = -I$(ELPA_ROOT)/include/elpa_openmp-$(ELPA_VERSION)/modules
ELPA_LDFLAGS = -L$(ELPA_ROOT)/lib -lelpa_openmp -Wl,-rpath,$(ELPA_ROOT)/lib

# Fortran API version requested in elpa_init
ELPA_API_VERSION = 20211125

AOCL_LDFLAGS = -L$(AOCL)/lib -lscalapack -lflame -laoclutils -lblis-mt -lstdc++ -lm \
	-Wl,-rpath,$(AOCL)/lib -Wl,-rpath,$(AOCC)/lib -Wl,-rpath,$(MPI_ROOT)/lib

LIBS=$(ELPA_LDFLAGS) $(AOCL_LDFLAGS)
EXTRA=-DMPI -DAOCL -DELPA -DELPA_API_VERSION=$(ELPA_API_VERSION) $(ELPA_FCFLAGS)
DIR=./bin/
# -march=znver2: Ryzen 3000 (Zen 2); change it for another CPU
COND=-cpp -O3 -march=znver2

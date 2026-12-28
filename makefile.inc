# Intel ifort (oneAPI 2022.2 / ifort 2021.7) + Intel MPI + MKL + ELPA (OpenMP).
#
# Before building:   module load elpa
# (loads ifort, Intel MPI 2021.7 and MKL 2022.2, and sets ELPA_ROOT).
# The installed ELPA was built with these same ifort/Intel MPI/MKL ScaLAPACK.

FOR=mpiifort
OMP=-qopenmp -shared-intel

# ifort ignores -J; the makefile only switches to -module for ifx, so force it
# here (override keeps the makefile's later assignment from replacing it).
override MOD_OUT_FLAG = -module ./build

# ELPA installation (exported by "module load elpa"; fallback path below).
ELPA_ROOT ?= /opt/programs/elpa/2026.02.002
ELPA_VERSION ?= 2026.02.002

# OpenMP-enabled ELPA, as required by the README (code passes nthreads to ELPA).
ELPA_FCFLAGS = -I$(ELPA_ROOT)/include/elpa_openmp-$(ELPA_VERSION)/modules
ELPA_LDFLAGS = -L$(ELPA_ROOT)/lib -lelpa_openmp -Wl,-rpath,$(ELPA_ROOT)/lib

# Fortran API version requested in elpa_init (ELPA 2026.02 supports it).
ELPA_API_VERSION = 20211125

# MKL replaces BLAS/LAPACK (threaded) and also supplies ScaLAPACK/BLACS for Intel MPI.
LIBS=$(ELPA_LDFLAGS) -qmkl=parallel -lmkl_scalapack_lp64 -lmkl_blacs_intelmpi_lp64
EXTRA=-DMPI -DMKL -DELPA -DELPA_API_VERSION=$(ELPA_API_VERSION) $(ELPA_FCFLAGS)
DIR=./bin/
COND=-fpp -O2

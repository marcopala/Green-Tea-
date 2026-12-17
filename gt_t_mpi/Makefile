# Green-Tea MPI version -- Intel MPI + Intel Fortran + sequential MKL.
#
FC90 ?= mpiifort
MODDIR = compiled
MKLROOT ?= /opt/intel/oneapi/mkl/latest
MKL_LIBDIR ?= $(if $(wildcard $(MKLROOT)/lib/intel64),$(MKLROOT)/lib/intel64,$(MKLROOT)/lib)
#OPT = -O0 -g -check bounds
OPT = -O3
F90_FLAGS ?= $(OPT) -qopenmp -traceback -diag-disable=10448 -fpp -I$(MODDIR) -module $(MODDIR)
LIBS ?= -L$(MKL_LIBDIR) -Wl,-rpath,$(MKL_LIBDIR) -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -lpthread -lm -ldl
OBJS = $(addprefix $(MODDIR)/,parallel_t.o static_t.o indata_t.o pseudopot_t.o fermi.o poisson_t.o negf_t.o)
.PHONY: all clean
all: gt_t.x
$(MODDIR):
	mkdir -p $@
$(MODDIR)/%.o: %.f90 | $(MODDIR)
	$(FC90) $(F90_FLAGS) -c $< -o $@
$(MODDIR)/indata_t.o: $(MODDIR)/static_t.o $(MODDIR)/parallel_t.o
$(MODDIR)/pseudopot_t.o: $(MODDIR)/indata_t.o
$(MODDIR)/poisson_t.o: $(MODDIR)/indata_t.o $(MODDIR)/fermi.o
$(MODDIR)/negf_t.o: $(MODDIR)/indata_t.o
$(MODDIR)/main_t.o: $(OBJS)
gt_t.x: $(OBJS) $(MODDIR)/main_t.o
	$(FC90) $(F90_FLAGS) $^ $(LIBS) -o $@
clean:
	rm -rf $(MODDIR) gt_t.x 

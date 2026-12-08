OPTIONS=-DFFTFINE
OPTIONS+=-Dsigma8
OPTIONS+=-DPID
OPTIONS+=-DZIPX
#OPTIONS+=-CB

MODEFILE:=$(wildcard *.f90)
OBJFILE:=$(addprefix ,$(notdir $(MODEFILE:.f90=.o)))

all: gadget.x  cicpower.x ic.x fof.x dsp.x cdm2nu.x # int2real.x# fof_merge.x #gadget_snap_fof.x
	@echo "made:" $^
IC_IMPL ?= original
ifeq ($(IC_IMPL),original)
IC_OBJECTS = ic.o parameters.o pencil_fft.o
else ifeq ($(IC_IMPL),tile_i4)
IC_OBJECTS = ic_multi.o parameters.o pencil_fft_c.o

# Recompile the tile entry point if the requested noise-mode or lightcone macros may differ.
ic_multi.o: ic_multi.f90 Makefile parameters.o pencil_fft_c.o force_ic_link
	$(FC) $(OFLAG) $(OPTIONS) $(IC_MULTI_OPTIONS) $(FFTFLAG) $< -o $@
pencil_fft_c.o: ../pencil_fft_c.f90 Makefile parameters.o
	$(FC) $(OFLAG) $(OPTIONS) $(FFTFLAG) $< -o $@
pencil_fft_c_r8.o: ../pencil_fft_c.f90 Makefile parameters.o
	$(FC) $(OFLAG) $(OPTIONS) $(FFTFLAG) -DIC_PENCIL_R8 $< -o $@
else
$(error Unsupported IC_IMPL '$(IC_IMPL)'; use original or tile_i4)
endif

# Both implementations use the same executable name. Always relink the selected
# entry point, even when switching back to objects older than the existing ic.x.
.PHONY: force_ic_link
ic.x: $(IC_OBJECTS) force_ic_link
	$(FC) $(XFLAG) $(OPTIONS) $(FFTFLAG) $(IC_OBJECTS) -o $@
force_ic_link:
cicpower.x: cicpower.o parameters.o pencil_fft.o powerspectrum.o# power_nu.o variables.o
	$(FC) $(XFLAG) $(OPTIONS) $(FFTFLAG) $^ -o $@
dsp.x: parameters.o pencil_fft.o powerspectrum.o displacement.o
	$(FC) $(XFLAG) $(OPTIONS) $(FFTFLAG) $^ -o $@
cdm2nu.x: cdm2nu.o parameters.o pencil_fft.o
	$(FC) $(XFLAG) $(OPTIONS) $(FFTFLAG)  $^ -o $@
gadget.x: write_gadget_format.o parameters.o
	$(FC) $(XFLAG) $(OPTIONS) $^ -o $@
FOF_CFLAGS ?= -O3 -std=c11
FOF_FFT_LIBS ?= -qmkl=sequential

fof.x: parameters.o variables.o bound.o atomic_dsu.o fof.o
	$(FC) $(XFLAG) $(OPTIONS) $^ $(FFTFLAG) $(FOF_FFT_LIBS) -o $@

bound.o: bound.f90 parameters.o
	$(FC) $(OFLAG) $(OPTIONS) $< -o $@
atomic_dsu.o: atomic_dsu.c
	$(CC) $(FOF_CFLAGS) -c $< -o $@
fof.o: fof.f90 parameters.o variables.o bound.o
	$(FC) $(OFLAG) $(OPTIONS) $(FFTFLAG) $< -o $@
int2real.x: parameters.o variables.o int2real.o
	$(FC) $(XFLAG) $(OPTIONS) $^ -o $@
fof_merge.x: parameters.o variables.o fof_merge.o
	$(FC) $(XFLAG) $(OPTIONS) $^ -o $@
gadget_snap_fof.x: parameters.o variables.o gadget_snap_fof.o particle_initialization.o buffer_grid.o buffer_particle.o
	$(FC) $(XFLAG) $(OPTIONS) $^ -o $@
multifields.x: parameters.o multifields.o
	$(FC) $(XFLAG) $(OPTIONS) $^ -o $@

parameters.o: Makefile ../basic_functions.f08
variables.o: parameters.o
particle_initialization.o: variables.o
buffer_grid.o: variables.o
buffer_particle.o: variables.o
ic.o:parameters.o pencil_fft.o #power_nu.o
gadget_snap_fof.o:parameters.o variables.o particle_initialization.o buffer_grid.o buffer_particle.o
cicpower.o: parameters.o pencil_fft.o powerspectrum.o

# cubefft.o: ../cubefft.f90
# 	$(FC) $(OFLAG) $(OPTIONS) $< -o $@ $(FFTFLAG)
# cicpower_global.o: ../neutrinos/cicpower_global.f90 variables.o cubefft.o pencil_fft.o parameters.o
# 	$(FC) $(OFLAG) $(OPTIONS) $< -o $@ $(FFTFLAG)
# power_nu.o: ../neutrinos/power_nu.f90 variables.o parameters.o cicpower_global.o
# 	$(FC) $(OFLAG) $(OPTIONS) $< -o $@ $(FFTFLAG)
parameters.o: ../parameters.f90
	$(FC) $(OFLAG) $(OPTIONS) $<
variables.o: ../variables.f90
	$(FC) $(OFLAG) $(OPTIONS) $<
particle_initialization.o: ../particle_initialization.f90
	$(FC) $(OFLAG) $(OPTIONS) $<
buffer_grid.o: ../buffer_grid.f90
	$(FC) $(OFLAG) $(OPTIONS) $<
buffer_particle.o: ../buffer_particle.f90
	$(FC) $(OFLAG) $(OPTIONS) $<
%.o: %.f90 Makefile parameters.o# pencil_fft.o powerspectrum.o
	$(FC) $(OFLAG) $(OPTIONS) $(FFTFLAG) $< -o $@
pencil_fft.o: ../pencil_fft.f90 parameters.o
	$(FC) $(OFLAG) $(OPTIONS) $< $(FFTFLAG)
*.o: Makefile

clean:
	rm -vf *.mod *.o *.out *.err *.x *~

FC = mpif90
FFLAGS ?= -O2 -Wall -Wextra -fcheck=all -fbacktrace

OBJECTS = standalone_parameters.o patch_communication.o diffusion_kernels.o fas_multigrid.o main.o

.PHONY: all run clean

all: standalone_diffusion

standalone_diffusion: $(OBJECTS)
	$(FC) $(FFLAGS) $(OBJECTS) -o $@
	mkdir -p output

standalone_parameters.o: standalone_parameters.f90
	$(FC) $(FFLAGS) -c $<

patch_communication.o: patch_communication.f90 standalone_parameters.o
	$(FC) $(FFLAGS) -c $<

diffusion_kernels.o: diffusion_kernels.f90 standalone_parameters.o
	$(FC) $(FFLAGS) -c $<

fas_multigrid.o: fas_multigrid.f90 diffusion_kernels.o
	$(FC) $(FFLAGS) -c $<

main.o: main.f90 standalone_parameters.o patch_communication.o diffusion_kernels.o fas_multigrid.o
	$(FC) $(FFLAGS) -c $<

run: standalone_diffusion
	mpirun --oversubscribe -np 6 ./standalone_diffusion

clean:
	rm -f *.o *.mod standalone_diffusion

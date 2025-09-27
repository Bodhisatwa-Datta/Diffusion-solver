FC = gfortran

FFLAGS = -O3 -march=native -funroll-loops -ffast-math -Wall -Wextra
# Uncomment below for OpenMP support
# FFLAGS += -fopenmp

EXEC = cart_multigrid.exe
SRC = cubedsphere_jacobi_mod.f90 cubedsphere_jacobi.f90 modules.f90
OBJ = modules.o cubedsphere_jacobi_mod.o cubedsphere_jacobi.o

all: $(EXEC)

$(EXEC): $(OBJ)
	$(FC) $(FFLAGS) -o $(EXEC) $(OBJ)
	# Uncomment for OpenMP linking
	# $(FC) $(FFLAGS) -o $(EXEC) $(OBJ) -fopenmp

%.o: %.f90
	$(FC) $(FFLAGS) -c $< -o $@

run: $(EXEC)
	./$(EXEC)
	

clean:
	rm -f $(OBJ) $(EXEC)

FC = gfortran

FFLAGS = -O3 -march=native -funroll-loops -ffast-math -Wall -Wextra \
         -Wno-unused-variable \
         -Wno-unused-dummy-argument \
         -Wno-maybe-uninitialized
# Uncomment below for OpenMP support
# FFLAGS += -fopenmp

EXEC = cart_multigrid.exe
SRC = cubedsphere_mg_mod.f90 cubedsphere_mg.f90 modules.f90
OBJ = modules.o cubedsphere_mg_mod.o cubedsphere_mg.o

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

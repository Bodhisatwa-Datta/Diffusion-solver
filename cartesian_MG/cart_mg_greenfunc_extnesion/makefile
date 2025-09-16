# Compiler
FC = gfortran

# Compiler flags
FFLAGS = -Wall -Wextra -O2
#FFLAGS = -g -O0

# Executable name
EXEC = cart_multigrid.exe

# Source files
SRC = cart_multigrid_mod.f90 cart_multigrid.f90 modules.f90 functions.f90

# Object files (order is important here)
OBJ = functions.o modules.o cart_multigrid_mod.o cart_multigrid.o 

# Default target: compile and link
all: $(EXEC)

# Compile the executable
$(EXEC): $(OBJ)
	$(FC) $(FFLAGS) -o $(EXEC) $(OBJ)

# Compile .f90 files into .o files
%.o: %.f90
	$(FC) $(FFLAGS) -c $< -o $@

# Run the program and then execute the Python script
run: $(EXEC)
	./$(EXEC)
	#python3 main_loop.py

# Clean up object files and executable
clean:
	rm -f $(OBJ) $(EXEC)

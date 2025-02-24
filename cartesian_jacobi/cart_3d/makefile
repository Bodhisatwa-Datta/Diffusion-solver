# Compiler
FC = gfortran

# Compiler flags
FFLAGS = -Wall -Wextra -O2

# Executable name
EXEC = cart_3d.exe

# Source files
SRC = cart_3d_mod.f90 cart_3d.f90

# Object files
OBJ = $(SRC:.f90=.o)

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

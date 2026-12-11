# Makefile for compiling a Fortran program using ifort

# Compiler
FC = ifort

# Compiler flags
FFLAGS = -convert big_endian -parallel -O2

# Source files
SRC_MOD = run_mod.f90
SRC_SUB = thermo_table.f90
SRC_MAIN = Sisters_BIN_2.f90

# Object files
OBJ_MOD = $(SRC_MOD:.f90=.o)
OBJ_SUB = $(SRC_SUB:.f90=.o)
OBJ_MAIN = $(SRC_MAIN:.f90=.o)

# Executable name
EXE = melting_HF1.exe

# Default target
all: $(EXE)

# Linking
$(EXE): $(OBJ_MOD) $(OBJ_SUB) $(OBJ_MAIN)
	$(FC) $(FFLAGS) -o $(EXE) $(OBJ_MAIN) $(OBJ_SUB) $(OBJ_MOD)

# Compilation
%.o: %.f90
	$(FC) $(FFLAGS) -c $< -o $@

# Clean build artifacts
clean:
	rm -f *.o *.mod $(EXE)

# Phony targets
.PHONY: all clean


# Makefile for OZE_c_solver
# Ornstein-Zernike Equation Solver (Spherical & Non-Spherical Closures)

CC ?= gcc

# Auto-detect GSL via pkg-config or active Conda environment (fallback to system libraries)
GSL_CFLAGS ?= $(shell pkg-config --cflags gsl 2>/dev/null)
GSL_LIBS   ?= $(shell pkg-config --libs gsl 2>/dev/null)

ifeq ($(GSL_CFLAGS),)
  ifneq ($(CONDA_PREFIX),)
    ifneq ($(wildcard $(CONDA_PREFIX)/include/gsl/gsl_vector.h),)
      GSL_CFLAGS = -I$(CONDA_PREFIX)/include
      GSL_LIBS = -L$(CONDA_PREFIX)/lib -lgsl -lgslcblas -lm -Wl,-rpath,$(CONDA_PREFIX)/lib
    endif
  endif
endif

# Optional OpenMP support: build with `make OPENMP=1`
OPENMP ?= 0
ifeq ($(OPENMP),1)
  OMP_FLAGS = -fopenmp
else
  OMP_FLAGS =
endif

BASE_CFLAGS = -std=c99 -D_POSIX_C_SOURCE=200809L -Wall -Wextra -Iinclude $(GSL_CFLAGS) $(OMP_FLAGS)
OPT_CFLAGS ?= -O2
CFLAGS     ?= $(BASE_CFLAGS) $(OPT_CFLAGS)
DEPFLAGS    = -MMD -MP
LIBS       ?= $(if $(GSL_LIBS),$(GSL_LIBS),-lgsl -lgslcblas -lm) $(OMP_FLAGS)

# Directories
SRC_DIR   = src
INC_DIR   = include
BUILD_DIR = build
OUT_DIR   = output
TEST_DIR  = tests

# Core Library Sources (everything except main.c)
LIB_SOURCES = $(SRC_DIR)/facdes2Y.c \
              $(SRC_DIR)/math_aux.c \
              $(SRC_DIR)/structures.c \
              $(SRC_DIR)/structures_nonspherical.c \
              $(SRC_DIR)/closures_nonspherical.c \
              $(SRC_DIR)/anderson_mixer.c \
              $(SRC_DIR)/hankel_transforms.c \
              $(SRC_DIR)/basis_nonspherical.c \
              $(SRC_DIR)/hs_reference.c \
              $(SRC_DIR)/solver_dipolar.c \
              $(SRC_DIR)/solver_mode2.c \
              $(SRC_DIR)/solver_ellipsoid.c

SOURCES     = $(SRC_DIR)/main.c $(LIB_SOURCES)
LIB_OBJECTS = $(patsubst $(SRC_DIR)/%.c,$(BUILD_DIR)/%.o,$(LIB_SOURCES))
OBJECTS     = $(BUILD_DIR)/main.o $(LIB_OBJECTS)
DEPS        = $(OBJECTS:.o=.d) $(BUILD_DIR)/test_unit.d
TARGET      = $(BUILD_DIR)/facdes_solver
UNIT_TARGET = $(BUILD_DIR)/test_unit

# Terminal Colors
GREEN = \033[0;32m
NC    = \033[0m

# Default Rule
all: dirs $(TARGET)
	@echo "$(GREEN)Build successful!$(NC)"
	@echo "Executable: $(TARGET)"

# Debug build
debug: clean
	@$(MAKE) OPT_CFLAGS="-g -O0" all

# AddressSanitizer + UndefinedBehaviorSanitizer build
asan: clean
	@$(MAKE) OPT_CFLAGS="-g -O1 -fsanitize=address,undefined -fno-omit-frame-pointer" \
	         LIBS="$(LIBS) -fsanitize=address,undefined" all $(UNIT_TARGET)

# Executable Linking Rule
$(TARGET): $(OBJECTS)
	@echo "Linking $(TARGET)..."
	$(CC) $(OBJECTS) $(LIBS) -o $(TARGET)

# C Unit Test Runner Linking Rule
$(UNIT_TARGET): $(TEST_DIR)/test_unit.c $(LIB_OBJECTS)
	@mkdir -p $(BUILD_DIR)
	@echo "Building unit test suite $(UNIT_TARGET)..."
	$(CC) $(CFLAGS) $(DEPFLAGS) $(TEST_DIR)/test_unit.c $(LIB_OBJECTS) $(LIBS) -o $(UNIT_TARGET)

# Object Files Compilation Rule
$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c
	@mkdir -p $(BUILD_DIR)
	@echo "Compiling $<..."
	$(CC) $(CFLAGS) $(DEPFLAGS) -c $< -o $@

-include $(DEPS)

# Clean Compiled Artifacts
clean:
	@echo "Cleaning compiled objects..."
	rm -f $(BUILD_DIR)/*.o $(BUILD_DIR)/*.d $(TARGET) $(UNIT_TARGET)
	@echo "$(GREEN)Clean complete!$(NC)"

# Clean All (including output .dat files)
cleanall: clean
	@echo "Cleaning output data files..."
	rm -f $(OUT_DIR)/*.dat
	@echo "$(GREEN)Clean complete (including .dat outputs)!$(NC)"

# Create Directory Structure
dirs:
	@mkdir -p $(SRC_DIR) $(INC_DIR) $(BUILD_DIR) $(OUT_DIR) examples docs reports

# C Unit Test Suite
test-unit: $(UNIT_TARGET)
	@echo "Running C unit tests..."
	@./$(UNIT_TARGET)
	@echo "$(GREEN)C unit tests passed!$(NC)"

# Fast Spherical Test (Hertzian)
test: $(TARGET)
	@echo "Running spherical test with Hertzian potential..."
	@./$(TARGET) --closure HNC --potential 13 --volfactor 0.3 --temp 1.0 --nodes 2048 --knodes 512 > /dev/null
	@echo "$(GREEN)Spherical test completed successfully!$(NC)"

# Fast Dipolar Closures Test (Mode 1: MSA, LHNC, QHNC, RHNC)
test-dipolar: $(TARGET)
	@echo "Running dipolar Mode 1 closures test suite (MSA, LHNC, QHNC, RHNC)..."
	@echo "  -> Testing MSA..."
	@./$(TARGET) --closure MSA  --potential 14 --volfactor 0.418879 --temp 1.0 --dipole 1.0 --nodes 1024 --rmax 15.0 > /dev/null
	@echo "  -> Testing LHNC..."
	@./$(TARGET) --closure LHNC --potential 14 --volfactor 0.418879 --temp 1.0 --dipole 1.0 --nodes 1024 --rmax 15.0 > /dev/null
	@echo "  -> Testing QHNC..."
	@./$(TARGET) --closure QHNC --potential 14 --volfactor 0.418879 --temp 1.0 --dipole 1.0 --nodes 1024 --rmax 15.0 > /dev/null
	@echo "  -> Testing RHNC..."
	@./$(TARGET) --closure RHNC --potential 14 --volfactor 0.418879 --temp 1.0 --dipole 1.0 --nodes 1024 --rmax 15.0 > /dev/null
	@echo "$(GREEN)All dipolar Mode 1 closures verified successfully!$(NC)"

# Fast Mode 2 Test (Basis Set II: MSA, RLHNC, QHNC, RHNC)
test-mode2: $(TARGET)
	@echo "Running dipolar Mode 2 closures test suite (MSA, RLHNC, QHNC, RHNC)..."
	@echo "  -> Testing Mode 2 MSA..."
	@./$(TARGET) --closure MSA   --potential 15 --volfactor 0.418879 --temp 1.0 --dipole 1.0 --nodes 512 --rmax 15.0 --output-dir output > /dev/null
	@echo "  -> Testing Mode 2 RLHNC..."
	@./$(TARGET) --closure RLHNC --potential 15 --volfactor 0.418879 --temp 1.0 --dipole 1.0 --nodes 512 --rmax 15.0 --output-dir output > /dev/null
	@echo "  -> Testing Mode 2 QHNC..."
	@./$(TARGET) --closure QHNC  --potential 15 --volfactor 0.418879 --temp 1.0 --dipole 1.0 --nodes 512 --rmax 15.0 --output-dir output > /dev/null
	@echo "  -> Testing Mode 2 RHNC..."
	@./$(TARGET) --closure RHNC  --potential 15 --volfactor 0.418879 --temp 1.0 --dipole 1.0 --nodes 512 --rmax 15.0 --output-dir output > /dev/null
	@echo "$(GREEN)All Mode 2 closures verified successfully!$(NC)"

# Fast Hard Ellipsoids Test (Potential 17: PY & HNC, prolate a/b = 3)
test-ellipsoid: $(TARGET)
	@echo "Running hard ellipsoids test suite (Potential 17: PY & HNC, a/b = 3)..."
	@echo "  -> Testing Hard Ellipsoids PY..."
	@./$(TARGET) --closure PY  --potential 17 --aspect-ratio 3.0 --rho-cp 0.5 --nodes 512 --quad-theta 24 --quad-phi 32 --thermo --output-dir output > /dev/null
	@echo "  -> Testing Hard Ellipsoids HNC..."
	@./$(TARGET) --closure HNC --potential 17 --aspect-ratio 3.0 --rho-cp 0.5 --nodes 512 --quad-theta 24 --quad-phi 32 --thermo --output-dir output > /dev/null
	@echo "$(GREEN)Hard ellipsoids PY & HNC verified successfully!$(NC)"

# Quantitative Physics & CLI Regression Suite
test-physics: $(TARGET)
	@echo "Running quantitative physics and CLI validation suite..."
	@python3 $(TEST_DIR)/test_physics_validation.py
	@echo "$(GREEN)Quantitative physics validation passed!$(NC)"

# Complete Test Suite
test-all: test-unit test test-dipolar test-mode2 test-ellipsoid test-physics
	@echo "$(GREEN)Full test suite passed successfully!$(NC)"

# Help Menu
help:
	@echo "Makefile for OZE_c_solver - Ornstein-Zernike Equation Solver"
	@echo ""
	@echo "Usage:"
	@echo "  make               - Build the optimized executable (use OPENMP=1 for OpenMP)"
	@echo "  make debug         - Build with debug symbols (-g -O0)"
	@echo "  make asan          - Build solver and unit tests with ASan + UBSan"
	@echo "  make clean         - Remove object files, dependency files, and binaries"
	@echo "  make cleanall      - Remove build artifacts and generated .dat outputs"
	@echo "  make test-unit     - Run C unit test suite"
	@echo "  make test          - Run fast spherical HNC test"
	@echo "  make test-dipolar  - Run fast dipolar Mode 1 test suite (MSA, LHNC, QHNC, RHNC)"
	@echo "  make test-mode2    - Run fast dipolar Mode 2 test suite (MSA, RLHNC, QHNC, RHNC)"
	@echo "  make test-ellipsoid- Run fast hard ellipsoids test suite (Potential 17: PY & HNC)"
	@echo "  make test-physics  - Run quantitative physics & CLI validation suite"
	@echo "  make test-all      - Run complete verification suite"
	@echo "  make mc-all        - Run full Monte Carlo benchmark pipeline and compile PDF report"
	@echo "  make report-mc     - Compile the Monte Carlo comparison academic PDF report"
	@echo "  make benchmark-all - Run Wertheim MSA analytical benchmark pipeline"
	@echo "  make report        - Compile the MSA benchmark academic PDF report"
	@echo "  make py-all          - Run Percus-Yevick hard-sphere analytical benchmark pipeline"
	@echo "  make ellipsoid-all   - Run Hard Ellipsoids (Talbot et al. 1990) suite and compile PDF report"
	@echo "  make report-ellipsoid- Regenerate Hard Ellipsoids Gnuplot figures and compile PDF report"
	@echo "  make help            - Display this help message"

# MSA Benchmark and Report Targets
benchmark-phase1: $(TARGET)
	@echo "Running Phase 1: Standard Cold-Start Benchmark..."
	python3 reports/msa_benchmark/scripts/run_phase1_cold_start.py

benchmark-phase2: $(TARGET)
	@echo "Running Phase 2: Temperature Continuation Ramps..."
	python3 reports/msa_benchmark/scripts/run_phase2_ramps.py

benchmark-phase3: $(TARGET)
	@echo "Running Phase 3: Direct Analytical S(k) Warm-Start..."
	python3 reports/msa_benchmark/scripts/run_phase3_ana_init.py

benchmark-plots:
	@echo "Generating Publication Figures (Figures 1 to 7 via Gnuplot)..."
	gnuplot reports/msa_benchmark/scripts/generate_plots.gp
	gnuplot reports/msa_benchmark/scripts/generate_fig5.gp
	gnuplot reports/msa_benchmark/scripts/generate_fig6_heatmap.gp
	gnuplot reports/msa_benchmark/scripts/generate_fig7_ana_init.gp

report:
	@echo "Compiling LaTeX Academic Report (MSA Benchmark)..."
	@cd reports/msa_benchmark && pdflatex -interaction=nonstopmode msa_benchmark_report.tex > /dev/null && pdflatex -interaction=nonstopmode msa_benchmark_report.tex > /dev/null
	@echo "$(GREEN)Report compiled: reports/msa_benchmark/msa_benchmark_report.pdf$(NC)"

benchmark-all:
	@bash reports/msa_benchmark/scripts/run_all_phases.sh

# Monte Carlo Simulation Benchmark Targets (Fries & Patey 1985 + Patey, Levesque & Weis 1979)
benchmark-mc: $(TARGET)
	@echo "Running Fries & Patey (1985) Benchmark Suite (MSA, LHNC, QHNC, RHNC)..."
	python3 reports/monte_carlo_benchmark/scripts/run_mc_benchmarks.py

plots-mc:
	@echo "Generating Fries & Patey (1985) Publication Figures (Figures 1 to 6 via Gnuplot)..."
	gnuplot reports/monte_carlo_benchmark/scripts/generate_mc_plots.gp

benchmark-plw: $(TARGET)
	@echo "Running Patey, Levesque & Weis (1979) Benchmark Suite (MSA, LHNC, QHNC, RHNC)..."
	python3 reports/monte_carlo_benchmark/scripts/run_plw_benchmarks.py

plots-plw:
	@echo "Generating Patey, Levesque & Weis (1979) Publication Figures (via Gnuplot)..."
	gnuplot reports/monte_carlo_benchmark/scripts/generate_plw_plots.gp

report-mc: plots-mc plots-plw
	@echo "Compiling Comprehensive Monte Carlo Academic Report..."
	@cd reports/monte_carlo_benchmark && pdflatex -interaction=nonstopmode monte_carlo_benchmark_report.tex > /dev/null && pdflatex -interaction=nonstopmode monte_carlo_benchmark_report.tex > /dev/null
	@echo "$(GREEN)Monte Carlo Report compiled: reports/monte_carlo_benchmark/monte_carlo_benchmark_report.pdf$(NC)"

mc-all: benchmark-mc benchmark-plw report-mc

# Percus-Yevick Hard Sphere Benchmark Targets (Wertheim-Thiele Exact Analytical Solution)
benchmark-py: $(TARGET)
	@echo "Running Percus-Yevick Hard Sphere Benchmark Suite across 7 packing fractions..."
	python3 reports/py_hard_sphere_benchmark/scripts/run_py_benchmark.py

plots-py:
	@echo "Generating Percus-Yevick Publication Figures (Figures 1 to 5 via Gnuplot)..."
	gnuplot reports/py_hard_sphere_benchmark/scripts/generate_py_plots.gp

report-py: plots-py
	@echo "Compiling Percus-Yevick Hard Sphere Academic Report..."
	@cd reports/py_hard_sphere_benchmark && pdflatex -interaction=nonstopmode py_hard_sphere_report.tex > /dev/null && pdflatex -interaction=nonstopmode py_hard_sphere_report.tex > /dev/null
	@echo "$(GREEN)Percus-Yevick Report compiled: reports/py_hard_sphere_benchmark/py_hard_sphere_report.pdf$(NC)"

py-all: benchmark-py plots-py report-py

# Hard Ellipsoids of Revolution (Talbot, Perera & Patey 1990) Targets
benchmark-ellipsoid: $(TARGET)
	@echo "Running Hard Ellipsoids (Talbot et al. 1990) benchmarks, EOS sweeps & phase diagram study..."
	python3 reports/hard_ellipsoids_talbot1990/scripts/run_all_ellipsoid_studies.py

plots-ellipsoid:
	@echo "Generating Hard Ellipsoids Publication Figures (Figs. 1a-8 via Gnuplot)..."
	@$(MAKE) -C reports/hard_ellipsoids_talbot1990 plots

report-ellipsoid:
	@echo "Compiling Hard Ellipsoids Academic Report..."
	@$(MAKE) -C reports/hard_ellipsoids_talbot1990 pdf
	@echo "$(GREEN)Hard Ellipsoids Report compiled: reports/hard_ellipsoids_talbot1990/hard_ellipsoids_report.pdf$(NC)"

ellipsoid-all: benchmark-ellipsoid report-ellipsoid

.PHONY: all debug asan clean cleanall dirs test-unit test test-dipolar test-mode2 test-ellipsoid test-physics test-all help \
        benchmark-phase1 benchmark-phase2 benchmark-phase3 benchmark-plots report benchmark-all \
        benchmark-mc plots-mc benchmark-plw plots-plw report-mc mc-all \
        benchmark-py plots-py report-py py-all \
        benchmark-ellipsoid plots-ellipsoid report-ellipsoid ellipsoid-all

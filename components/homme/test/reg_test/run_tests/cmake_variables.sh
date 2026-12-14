# These variables are set by CMake
HOMME_DIR=@Homme_Build_DIR@

# The location of the baseline results
HOMME_BASELINE_DIR=@Homme_Baseline_DIR@

# Whether the tests should skip the comparison against baseline results
HOMME_SKIP_BASELINE_COMPARE=@HOMME_SKIP_BASELINE_COMPARE@

# The location of the baseline results
HOMME_DEFAULT_BASELINE_DIR=${HOMME_DIR}/tests/baseline

# The location of the tests directory
HOMME_TESTING_DIR=${HOMME_DIR}/tests

# The cprnc Netcdf comparison tool
CPRNC_BINARY=@CPRNC_BINARY@

# The cprnc Netcdf comparison tool
PYTHON_EXECUTABLE=@PYTHON_EXECUTABLE@

# Whether to run the OpenMP tests
RUN_OPENMP=@ENABLE_HORIZ_OPENMP@

# User defined MPI executable
MPI_EXEC="@MPIEXEC_EXECUTABLE@"

# User defined flag for the number of MPI ranks
MPI_NUMPROC_FLAG="@MPIEXEC_NUMPROC_FLAG@"

# User defined MPI options
MPI_OPTIONS="@HOMME_MPIEXEC_PREFLAGS_STR@"

# User defined MPI options, after the executable
MPI_POSTFLAGS="@HOMME_MPIEXEC_POSTFLAGS_STR@"

# Machine
HOMME_MACHINE=@HOMME_MACHINE@

# Per-test timeout in seconds for runTestsStd() (0 = no limit)
HOMME_TESTING_TIMELIMIT=@HOMME_TESTING_TIMELIMIT@

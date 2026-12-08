import os


def apply(config, settings):
    config["CMAKE_C_FLAGS_RELEASE"] += " -O2"
    config["CMAKE_Fortran_FLAGS_RELEASE"] += " -O2"

    # Only needed by the unit tests, so it is fine if the pfunit module is not loaded
    if settings.mpilib == "mpi-serial" and not settings.threaded and "SEMS_PFUNIT_ROOT" in os.environ:
        config["PFUNIT_PATH"] = os.environ["SEMS_PFUNIT_ROOT"]

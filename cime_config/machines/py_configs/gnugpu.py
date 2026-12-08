from gnu import apply as apply_gnu


def apply(config, settings):
    apply_gnu(config, settings)
    config["CMAKE_Fortran_FLAGS_DEBUG"] += " -fcheck=bounds"

"""A model with CPL7 field names, for the Fortran cap test: it shows where each column came from."""
import numpy as np


def create_emulator(config):
    return Model()


class Model:
    def __init__(self):
        self.time = (0, 0)
        self.calls = 0

    def set_time(self, ymd, tod):
        self.time = (ymd, tod)

    def infer(self, inputs, outputs):
        # global column index, so the cap can check the gather/scatter order
        outputs["Faxa_lwdn"][:] = np.arange(inputs["Sx_t"].size, dtype=float)
        outputs["Sa_tbot"][:] = inputs["Sx_t"] + 1000.0 * inputs["Sf_lfrac"]
        outputs["Sa_pbot"][:] = self.time[0] + self.time[1] / 86400.0
        self.calls += 1
        if "Sa_z" in outputs:  # the restart test's config exports the call count
            outputs["Sa_z"][:] = self.calls

    def write_restart(self, path):
        with open(path, "w") as f:
            f.write(str(self.calls))

    def read_restart(self, path):
        with open(path) as f:
            self.calls = int(f.read())

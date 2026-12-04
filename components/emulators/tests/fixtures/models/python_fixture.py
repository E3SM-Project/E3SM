"""Python models the Python backend test runs. They need only numpy."""


def create_emulator(config):
    return Model(config)


def create_broken(config):
    raise RuntimeError("deliberate failure in the factory")


class Model:
    """y = scale * x + step, and the sum of x over its last dimension."""

    def __init__(self, config):
        if config["model_path"] != "fixture.ckpt":
            raise ValueError(f"unexpected model_path {config['model_path']!r}")
        # Options arrive as strings
        self.scale = float(config["scale"])
        self.steps = 0
        self.finalized = False
        self.finalize_marker = config.get("finalize_marker")
        self.fail_finalize = config.get("fail_finalize") == "true"

    def infer(self, inputs, outputs):
        x = inputs["x"]
        if x.flags.writeable:
            raise AssertionError("input 'x' is writeable")
        if x.dtype != "float64" or not x.flags.c_contiguous:
            raise AssertionError("input 'x' is not a C-ordered float64 array")
        if self.scale < 0:
            raise RuntimeError("deliberate failure in infer")

        self.steps += 1
        outputs["y"][:] = self.scale * x + self.steps
        outputs["row_sum"][:] = x.sum(axis=-1)

    def finalize(self):
        if self.finalized:
            raise AssertionError("finalize() was called twice")
        self.finalized = True
        if self.finalize_marker:
            with open(self.finalize_marker, "w") as marker:
                marker.write("finalized")
        if self.fail_finalize:
            raise RuntimeError("deliberate failure in finalize")

def create_clocked(config):
    return Clocked()


class Clocked:
    """Writes the time it was last given: [ymd, tod, number of set_time calls]."""

    def __init__(self):
        self.time = (0, 0)
        self.calls = 0

    def set_time(self, ymd, tod):
        if not (isinstance(ymd, int) and isinstance(tod, int)):
            raise AssertionError("set_time takes two ints")
        self.time = (ymd, tod)
        self.calls += 1

    def infer(self, inputs, outputs):
        outputs["time"][:] = [self.time[0], self.time[1], self.calls]

    def write_restart(self, path):
        with open(path, "w") as f:
            f.write(f"{self.time[0]} {self.time[1]} {self.calls}")

    def read_restart(self, path):
        with open(path) as f:
            ymd, tod, calls = (int(x) for x in f.read().split())
        self.time, self.calls = (ymd, tod), calls

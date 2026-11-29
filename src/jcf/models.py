"""Member models. GGM and GLM come from quantdiffforecast; RICH and GOMK are ports
of jcf_code/models/RICH.m and GOMK.m. They live in a module (not __main__) so the
parallel bootstrap workers can import them."""
import sys

import numpy as np
from quantdiffforecast.models import GGM, GLM  # noqa: F401

REALMIN = sys.float_info.min


def RICH(t, x, p, extra0=None):
    """Richards: dC/dt = r C (1 - (C/K)^a);  p = [r, a, K]."""
    return np.array([p[0] * x[0] * (1 - (x[0] / p[2]) ** p[1])])


def GOMK(t, x, p, extra0=None):
    """Gompertz, autonomous form: dC/dt = r C log(K/C);  p = [r, K]."""
    C = max(x[0], REALMIN)
    return np.array([p[0] * C * np.log(p[1] / C)])


MODELS = {
    "GGM": (GGM, ["r", "p"]),
    "GLM": (GLM, ["r", "p", "K"]),
    "RICH": (RICH, ["r", "a", "K"]),
    "GOMK": (GOMK, ["r", "K"]),
}

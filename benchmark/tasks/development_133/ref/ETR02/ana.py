"""ETR01 verification: analytical third-type (flux) inlet solution (van Genuchten and Alves, 1982),
grid / time-step refinement, and the first-type (Dirichlet) solution for contrast."""
import json
from pathlib import Path

import numpy as np
from scipy.special import erfc, erfcx



HERE = Path(__file__).resolve().parent


def third_type(x, t, v, D, R=1.0):
    a = (R * x - v * t) / (2 * np.sqrt(D * R * t))
    b = (R * x + v * t) / (2 * np.sqrt(D * R * t))
    term3 = 0.5 * (1 + v * x / D + v * v * t / (D * R)) * erfcx(b) * np.exp(v * x / D - b * b)
    return 0.5 * erfc(a) + np.sqrt(v * v * t / (np.pi * D * R)) * np.exp(-a * a) - term3


def first_type(x, t, v, D, R=1.0):
    a = (R * x - v * t) / (2 * np.sqrt(D * R * t))
    b = (R * x + v * t) / (2 * np.sqrt(D * R * t))
    return 0.5 * (erfc(a) + erfcx(b) * np.exp(v * x / D - b * b))



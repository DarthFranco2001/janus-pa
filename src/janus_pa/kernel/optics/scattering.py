"""Conversions between reduced and total scattering coefficients."""

import numpy as np
from numpy.typing import ArrayLike, NDArray

from .absorption import _nonnegative


def reduced_to_scattering(mu_s_prime: ArrayLike, g: ArrayLike) -> NDArray[np.float64]:
    """Return mu_s_prime/(1-g), requiring mu_s_prime >= 0 and 0 <= g < 1.

    Inputs broadcast under NumPy rules. Both coefficients use m^-1 and g
    is dimensionless. Scalar inputs produce a zero-dimensional array.
    """
    reduced = _nonnegative(mu_s_prime, "mu_s_prime")
    anisotropy = _nonnegative(g, "g")
    if np.any(anisotropy >= 1):
        raise ValueError("g must satisfy 0 <= g < 1.")
    with np.errstate(over="ignore", invalid="ignore"):
        result = reduced / (1 - anisotropy)
    return _nonnegative(result, "mu_s")

"""Absorption in m^-1; molar coefficients in m^2/mol and c in mol/m^3."""

import numpy as np
from numpy.typing import ArrayLike, NDArray


def _nonnegative(value: ArrayLike, name: str) -> NDArray[np.float64]:
    array = np.asarray(value, dtype=float)
    if not np.all(np.isfinite(array)) or np.any(array < 0):
        raise ValueError(f"{name} must be finite and nonnegative.")
    return array


def molar_absorption(kappa: ArrayLike, concentration: ArrayLike) -> NDArray[np.float64]:
    """Return c*kappa with NumPy broadcasting and no unit conversion.

    Scalar inputs produce a zero-dimensional array. Invalid physical inputs
    and nonfinite results (including overflow) raise ValueError.
    """
    kappa = _nonnegative(kappa, "kappa")
    concentration = _nonnegative(concentration, "concentration")
    with np.errstate(over="ignore", invalid="ignore"):
        result = concentration * kappa
    return _nonnegative(result, "absorption")


def combine_absorption(*contributions: ArrayLike) -> NDArray[np.float64]:
    """Sum one or more nonnegative absorption terms using broadcasting."""
    if not contributions:
        raise ValueError("At least one absorption contribution is required.")
    terms = [_nonnegative(term, "contribution") for term in contributions]
    result = np.zeros(np.broadcast_shapes(*(term.shape for term in terms)))
    with np.errstate(over="ignore", invalid="ignore"):
        for term in terms:
            result += term
    return _nonnegative(result, "combined absorption")

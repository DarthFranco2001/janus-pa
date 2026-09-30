"""Tissue-agnostic analytic power-law spectral evaluation."""

import numpy as np
from numpy.typing import ArrayLike, NDArray


def power_law_spectrum(
    wavelength_nm: ArrayLike,
    amplitude: float,
    exponent: float,
    reference_wavelength_nm: float = 500.0,
) -> NDArray[np.float64]:
    """Return amplitude * (wavelength/reference)**(-exponent).

    Output units equal amplitude units; no conversion or fitting is performed.
    This evaluator imposes no empirical validity interval. The caller must
    retain source support and decide where model predictions are appropriate.
    """
    wave = np.asarray(wavelength_nm, dtype=float)
    if not np.all(np.isfinite(wave)) or np.any(wave <= 0):
        raise ValueError("Wavelengths must be finite and positive.")
    for name, value in (
        ("amplitude", amplitude),
        ("exponent", exponent),
        ("reference_wavelength_nm", reference_wavelength_nm),
    ):
        if np.ndim(value) != 0 or not np.isfinite(value):
            raise ValueError(f"{name} must be a finite scalar.")
    if reference_wavelength_nm <= 0:
        raise ValueError("reference_wavelength_nm must be positive.")
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        result = np.asarray(amplitude * (wave / reference_wavelength_nm) ** (-exponent))
    if not np.all(np.isfinite(result)):
        raise ValueError("Power-law evaluation produced nonfinite values.")
    return result

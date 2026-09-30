"""Spectral evaluation with explicit source support and extrapolation."""

from .interpolation import ExtrapolationPolicy, PchipSpectrum
from .power_law import power_law_spectrum
from .selection import (
    DualWavelengthSelection,
    NoAdmissiblePairError,
    SelectionCriterion,
    select_dual_wavelength_pair,
)

__all__ = [
    "DualWavelengthSelection",
    "ExtrapolationPolicy",
    "NoAdmissiblePairError",
    "PchipSpectrum",
    "SelectionCriterion",
    "power_law_spectrum",
    "select_dual_wavelength_pair",
]

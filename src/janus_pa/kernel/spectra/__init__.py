"""Spectral evaluation with explicit source support and extrapolation."""

from .interpolation import ExtrapolationPolicy, PchipSpectrum
from .power_law import power_law_spectrum

__all__ = ["ExtrapolationPolicy", "PchipSpectrum", "power_law_spectrum"]

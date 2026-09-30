"""One-dimensional PCHIP interpolation, retaining the original support."""

from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.interpolate import PchipInterpolator

ExtrapolationPolicy = Literal["error", "pchip"]


@dataclass(frozen=True, slots=True, eq=False)
class PchipSpectrum:
    """Copied, read-only 1-D samples; wavelengths are in nm.

    Wavelengths must be positive and strictly increasing. Duplicate reduction
    and sorting belong to the caller's data policy. Values must be finite but
    may be signed, so this evaluator is also usable for non-optical spectra.
    """

    wavelengths_nm: NDArray[np.float64]
    values: NDArray[np.float64]

    def __post_init__(self) -> None:
        x = np.array(self.wavelengths_nm, dtype=float, copy=True)
        y = np.array(self.values, dtype=float, copy=True)
        if x.ndim != 1 or x.size < 2 or y.shape != x.shape:
            raise ValueError("A spectrum requires matching 1-D arrays of >= 2 samples.")
        if not np.all(np.isfinite(x)) or np.any(x <= 0):
            raise ValueError("Wavelengths must be finite and positive.")
        if np.any(np.diff(x) <= 0):
            raise ValueError("Source wavelengths must be strictly increasing.")
        if not np.all(np.isfinite(y)):
            raise ValueError("Spectral values must be finite.")
        x.setflags(write=False)
        y.setflags(write=False)
        object.__setattr__(self, "wavelengths_nm", x)
        object.__setattr__(self, "values", y)

    @property
    def support_nm(self) -> tuple[float, float]:
        """Closed support interval of the source samples, never extended."""
        return float(self.wavelengths_nm[0]), float(self.wavelengths_nm[-1])

    def evaluate(
        self,
        wavelengths_nm: ArrayLike,
        *,
        extrapolation: ExtrapolationPolicy = "error",
    ) -> NDArray[np.float64]:
        """Evaluate PCHIP, preserving query shape (including scalar shape).

        ``error`` rejects queries outside support; ``pchip`` explicitly permits
        SciPy's endpoint-polynomial extrapolation. No clipping is performed.
        Extrapolated values may be unphysical; optical callers must validate.
        """
        if extrapolation not in ("error", "pchip"):
            raise ValueError("extrapolation must be 'error' or 'pchip'.")
        query = np.asarray(wavelengths_nm, dtype=float)
        if not np.all(np.isfinite(query)) or np.any(query <= 0):
            raise ValueError("Requested wavelengths must be finite and positive.")
        lower, upper = self.support_nm
        if extrapolation == "error" and np.any((query < lower) | (query > upper)):
            raise ValueError(
                f"Requested wavelengths exceed source support {self.support_nm} nm."
            )
        result = np.asarray(
            PchipInterpolator(
                self.wavelengths_nm, self.values, extrapolate=extrapolation == "pchip"
            )(query)
        )
        if not np.all(np.isfinite(result)):
            raise ValueError("PCHIP evaluation produced nonfinite values.")
        return result

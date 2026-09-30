"""Assign homogeneous material properties to the existing 3-D geometry."""

from dataclasses import dataclass
from numbers import Integral

import numpy as np
from numpy.typing import NDArray

from ..build_geometry import PhantomGeometry
from .composition import PhantomOpticalProperties


@dataclass(frozen=True, slots=True, eq=False)
class OpticalMaps:
    """One wavelength's writable (x, y, z) maps; coefficients are in m^-1."""

    wavelength_nm: float
    mu_a: NDArray[np.float64]
    mu_s: NDArray[np.float64]
    g: NDArray[np.float64]


def build_optical_maps(
    geometry: PhantomGeometry,
    properties: PhantomOpticalProperties,
    *,
    wavelength_index: int | None = None,
) -> OpticalMaps:
    """Return three arrays matching geometry shape, without changing masks.

    A spectral (1-D) composition requires an explicit wavelength_index; scalar
    composition needs no index. Iterate over requested indices to obtain one
    3-D map set at a time without allocating a large 4-D spectral volume.
    Vessel/tumor overlap is an error, not a precedence rule. Deposits add only
    absorption within tumor. Background is the complement of vessel | tumor.
    """
    masks = (geometry.vessel_mask, geometry.tumor_mask, geometry.deposition_mask)
    shape = np.shape(masks[0])
    for mask in masks:
        if (
            not isinstance(mask, np.ndarray)
            or mask.dtype != np.bool_
            or mask.ndim != 3
            or mask.shape != shape
        ):
            raise ValueError(
                "Geometry masks must be boolean 3-D arrays with identical shapes."
            )
    vessel, tumor, deposition = masks
    if np.any(vessel & tumor):
        raise ValueError("Vessel and tumor masks overlap.")
    if np.any(deposition & ~tumor):
        raise ValueError("Deposition mask must be a subset of tumor.")

    if properties.wavelengths_nm.ndim == 0:
        if wavelength_index is not None:
            raise ValueError("Scalar composition does not take a wavelength_index.")
        index = ()
    else:
        if isinstance(wavelength_index, (bool, np.bool_)) or not isinstance(
            wavelength_index, Integral
        ):
            raise ValueError(
                "Spectral composition requires an integer wavelength_index."
            )
        if not 0 <= wavelength_index < properties.wavelengths_nm.size:
            raise ValueError("wavelength_index is out of range.")
        index = int(wavelength_index)

    maps = {}
    for name in ("mu_a", "mu_s", "g"):
        array = np.full(shape, getattr(properties.adipose, name)[index], dtype=float)
        array[tumor] = getattr(properties.carcinoma, name)[index]
        array[vessel] = getattr(properties.blood, name)[index]
        maps[name] = array
    maps["mu_a"][deposition] += properties.gc_mu_a[index]
    if not np.all(np.isfinite(maps["mu_a"])):
        raise ValueError("Deposited absorption is nonfinite.")
    return OpticalMaps(float(properties.wavelengths_nm[index]), **maps)

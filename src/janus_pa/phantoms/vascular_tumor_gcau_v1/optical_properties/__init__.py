"""Curated inputs -> effective phantom composition -> optical voxel maps."""

from .composition import (
    BreastScatteringFit,
    MaterialProperties,
    OpticalData,
    OpticalParameters,
    PhantomOpticalProperties,
    compose_optical_properties,
    load_optical_data,
    load_optical_parameters,
)
from .maps import OpticalMaps, build_optical_maps
from .spectral_selection import (
    select_gcau_wavelength_pair,
    select_gcau_wavelength_pairs,
)

__all__ = [
    "BreastScatteringFit",
    "MaterialProperties",
    "OpticalData",
    "OpticalMaps",
    "OpticalParameters",
    "PhantomOpticalProperties",
    "build_optical_maps",
    "compose_optical_properties",
    "load_optical_data",
    "load_optical_parameters",
    "select_gcau_wavelength_pair",
    "select_gcau_wavelength_pairs",
]

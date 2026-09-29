"""Generate one intratumoral GC-AuNP deposit following MATLAB geometry rules.

``generate_deposition_candidate`` consumes the loaded ``[deposits]`` section
and the SAME NumPy generator used for the corresponding tumor attempt. It
returns ``None`` when the deposit fails validation. The caller must then reject
the entire tumor/deposit pair. There is no independent seed or retry loop here.

Coordinates and array axes follow (x, y, z), with continuous zero-based voxel
positions, as in ``vessel.py``. Physical positions equal voxel positions times
``voxel_size_mm``. No file I/O, plotting, or material assignment is performed.
All configurable values come from ``parameters.toml`` without defaults.

The private amorphous-mass and clipping helpers are shared with ``tumor.py``
to reproduce ``addPerivascularTumors3D.m`` without a third geometry module.
Constants below are fixed MATLAB algorithm rules, not tunable defaults.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, fields
from math import ceil, pi

import numpy as np
from numpy.typing import NDArray

from .vessel import _check_keys, _integer, _normalize, _real, _real_array

__all__ = ["DepositionCandidate", "generate_deposition_candidate"]

_MINIMUM_DEPTH_VOX = -0.5
_CONTACT_CENTER_OFFSET_VOX = 0.5
_LONGITUDINAL_JITTER_SCALE = 0.65


@dataclass(slots=True, eq=False)
class DepositionCandidate:
    """A valid deposit proposal; acceptance of its tumor is still the caller's job.

    ``deposition_mask`` is an owned boolean volume, contained in the supplied
    tumor mask. ``contact_voxels`` counts its overlap with the outer 3x3x3
    vascular neighborhood, not a physical contact area. The nominal radius
    is a construction scale, not a measured radius of the irregular union.
    """

    deposition_mask: NDArray[np.bool_]
    center_vox: NDArray[np.float64]
    radius_mm: float
    contact_voxels: int
    voxel_size_mm: float

    @property
    def center_mm(self) -> NDArray[np.float64]:
        """Return the nominal center in millimeters, with no half-voxel offset."""
        return self.center_vox * self.voxel_size_mm

    @property
    def volume_mm3(self) -> float:
        """Binary-mask volume after intersection and depth clipping."""
        return int(np.count_nonzero(self.deposition_mask)) * self.voxel_size_mm**3


@dataclass(frozen=True, slots=True, eq=False)
class _Parameters:
    """Validated values from the complete deposit table."""

    radius_range_mm: NDArray[np.float64]
    center_depth_range_mm: NDArray[np.float64]
    maximum_penetration_mm: float
    contact_radius_mm: float
    lobules: int
    lobule_scale_range: NDArray[np.float64]
    axis_scale_range: NDArray[np.float64]
    jitter_fraction: float
    main_axis_scales: NDArray[np.float64]
    minimum_voxels: int
    minimum_contact_voxels: int


def generate_deposition_candidate(
    tumor_mask: NDArray[np.bool_],
    wall_point_vox: NDArray[np.float64],
    outward_direction: NDArray[np.float64],
    vessel_outer_shell: NDArray[np.bool_],
    voxel_size_mm: float,
    deposit_parameters: Mapping[str, object],
    rng: np.random.Generator,
) -> DepositionCandidate | None:
    """Propose and validate exactly one deposit inside a candidate tumor.

    Supply the tumor mask AFTER vascular exclusion, its wall point and unit
    outward normal, and ``vessel_neighborhood & ~vessel_mask`` where the
    neighborhood uses all 27 positions in a 3x3x3 cube and zero padding.
    Use the shared generator initialized from ``[tumors].seed``; this function
    consumes it in place but never modifies any input mask or mapping.

    Missing, unknown, or invalid parameters raise ``ValueError``. Non-mapping
    tables and non-Generator random streams raise ``TypeError``. Geometrically
    invalid proposals return ``None``. No retry, mask commit, or independent
    random stream is introduced. Depth is a projection along the normal from
    the wall point, not the nearest distance to a vascular surface.
    """
    p = _parse_parameters(deposit_parameters)
    _check_mask(tumor_mask, "tumor_mask")
    _check_mask(vessel_outer_shell, "vessel_outer_shell", tumor_mask.shape)
    wall = _vector(wall_point_vox, "wall_point_vox")
    direction = _vector(outward_direction, "outward_direction")
    if not np.isclose(np.linalg.norm(direction), 1.0, rtol=1e-12, atol=1e-12):
        raise ValueError("outward_direction must be a unit vector.")
    step = _positive(voxel_size_mm, "voxel_size_mm")
    if not isinstance(rng, np.random.Generator):
        raise TypeError("rng must be a numpy.random.Generator shared with the tumor.")
    return _generate_candidate(
        tumor_mask, wall, direction, vessel_outer_shell, step, p, rng
    )


def _generate_candidate(
    tumor_mask: NDArray[np.bool_],
    wall: NDArray[np.float64],
    direction: NDArray[np.float64],
    shell: NDArray[np.bool_],
    step: float,
    p: _Parameters,
    rng: np.random.Generator,
) -> DepositionCandidate | None:
    """Apply the MATLAB deposit block using already-validated inputs."""
    radius_mm = _random_in_range(rng, p.radius_range_mm)
    penetration_mm = _random_in_range(rng, p.center_depth_range_mm)
    center = wall + (penetration_mm / step) * direction
    mask = _build_amorphous_mass(
        tumor_mask.shape,
        center,
        direction,
        radius_mm / step,
        p.lobules,
        p.lobule_scale_range,
        p.axis_scale_range,
        p.jitter_fraction,
        p.main_axis_scales,
        rng,
    )
    _rasterize_sphere(
        mask, wall + _CONTACT_CENTER_OFFSET_VOX * direction, p.contact_radius_mm / step
    )
    mask &= tumor_mask
    _restrict_to_slab(
        mask, wall, direction, _MINIMUM_DEPTH_VOX, p.maximum_penetration_mm / step
    )
    if np.count_nonzero(mask) < p.minimum_voxels:
        return None
    contact = int(np.count_nonzero(mask & shell))
    if contact < p.minimum_contact_voxels:
        return None
    return DepositionCandidate(mask, center, radius_mm, contact, step)


def _build_amorphous_mass(
    shape: tuple[int, int, int],
    center: NDArray[np.float64],
    direction: NDArray[np.float64],
    radius_vox: float,
    lobules: int,
    lobule_scale_range: NDArray[np.float64],
    axis_scale_range: NDArray[np.float64],
    jitter_fraction: float,
    main_axis_scales: NDArray[np.float64],
    rng: np.random.Generator,
) -> NDArray[np.bool_]:
    """Union a main ellipsoid and lobules in the original random-draw order."""
    mask = np.zeros(shape, dtype=np.bool_)
    direction = _normalize(direction)
    u, v = _perpendicular_basis(direction)
    rotation = _oriented_basis(direction, 2.0 * pi * rng.random())
    _rasterize_ellipsoid(mask, center, radius_vox * main_axis_scales, rotation)
    for _ in range(lobules):
        longitudinal = (
            _LONGITUDINAL_JITTER_SCALE
            * jitter_fraction
            * radius_vox
            * (2.0 * rng.random() - 1.0)
        )
        lateral_u = jitter_fraction * radius_vox * (2.0 * rng.random() - 1.0)
        lateral_v = jitter_fraction * radius_vox * (2.0 * rng.random() - 1.0)
        lobule_center = (
            center + longitudinal * direction + lateral_u * u + lateral_v * v
        )
        scale = _random_in_range(rng, lobule_scale_range)
        axes = np.array([_random_in_range(rng, axis_scale_range) for _ in range(3)])
        semiaxes = radius_vox * scale * axes
        rotation = _oriented_basis(direction, 2.0 * pi * rng.random())
        _rasterize_ellipsoid(mask, lobule_center, semiaxes, rotation)
    return mask


def _perpendicular_basis(
    direction: NDArray[np.float64],
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Use MATLAB's reference-axis switch for a right-handed local frame."""
    direction = _normalize(direction)
    reference = np.array([0.0, 0.0, 1.0])
    if abs(float(np.dot(direction, reference))) > 0.90:
        reference = np.array([0.0, 1.0, 0.0])
    u = _normalize(np.cross(direction, reference))
    return u, _normalize(np.cross(direction, u))


def _oriented_basis(direction: NDArray[np.float64], spin: float) -> NDArray[np.float64]:
    """Place the longitudinal direction in the first rotation-matrix column."""
    direction = _normalize(direction)
    u, v = _perpendicular_basis(direction)
    return np.column_stack(
        (
            direction,
            np.cos(spin) * u + np.sin(spin) * v,
            -np.sin(spin) * u + np.cos(spin) * v,
        )
    )


def _local_block(
    shape: tuple[int, int, int],
    center: NDArray[np.float64],
    radius: float,
) -> tuple[tuple[slice, ...], tuple[NDArray[np.float64], ...]] | None:
    """Clip a MATLAB-style inclusive raster bounding box to the array."""
    lower = np.maximum(0, np.floor(center - radius)).astype(np.intp)
    upper = np.minimum(np.asarray(shape) - 1, np.ceil(center + radius)).astype(np.intp)
    if np.any(lower > upper):
        return None
    block = tuple(
        slice(int(lo), int(hi) + 1) for lo, hi in zip(lower, upper, strict=True)
    )
    coordinates = tuple(
        np.arange(lo, hi + 1, dtype=np.float64) - c
        for lo, hi, c in zip(lower, upper, center, strict=True)
    )
    return block, coordinates


def _rasterize_ellipsoid(
    mask: NDArray[np.bool_],
    center: NDArray[np.float64],
    semiaxes: NDArray[np.float64],
    rotation: NDArray[np.float64],
) -> None:
    """Add a rotated ellipsoid in place using a bounded local voxel block."""
    local = _local_block(mask.shape, center, ceil(float(np.max(semiaxes))))
    if local is None:
        return
    block, (x, y, z) = local
    dx, dy, dz = x[:, None, None], y[None, :, None], z[None, None, :]
    squared_distance = sum(
        (
            (rotation[0, i] * dx + rotation[1, i] * dy + rotation[2, i] * dz)
            / semiaxes[i]
        )
        ** 2
        for i in range(3)
    )
    mask[block] |= squared_distance <= 1.0


def _rasterize_sphere(
    mask: NDArray[np.bool_],
    center: NDArray[np.float64],
    radius: float,
) -> None:
    """Add a sphere using the original inclusive squared-distance test."""
    local = _local_block(mask.shape, center, radius)
    if local is None:
        return
    block, (x, y, z) = local
    mask[block] |= (
        x[:, None, None] ** 2 + y[None, :, None] ** 2 + z[None, None, :] ** 2
        <= radius**2
    )


def _restrict_to_slab(
    mask: NDArray[np.bool_],
    origin: NDArray[np.float64],
    direction: NDArray[np.float64],
    minimum: float,
    maximum: float,
) -> None:
    """Remove occupied voxels outside inclusive projected-depth limits in place."""
    coordinates = np.argwhere(mask)
    depth = (coordinates - origin) @ direction
    outside = coordinates[(depth < minimum) | (depth > maximum)]
    mask[tuple(outside.T)] = False


def _random_in_range(rng: np.random.Generator, interval: NDArray[np.float64]) -> float:
    """Consume one draw even when the interval endpoints are equal, as MATLAB does."""
    return float(interval[0] + (interval[1] - interval[0]) * rng.random())


def _positive(value: object, name: str) -> float:
    result = _real(value, name)
    if result <= 0:
        raise ValueError(f"{name} must be strictly positive.")
    return result


def _nonnegative(value: object, name: str) -> float:
    result = _real(value, name)
    if result < 0:
        raise ValueError(f"{name} must be nonnegative.")
    return result


def _interval(value: object, name: str, *, positive: bool) -> NDArray[np.float64]:
    array = _real_array(value, name)
    if array.shape != (2,) or array[0] > array[1]:
        raise ValueError(f"{name} must be an ordered [low, high] pair.")
    if (positive and array[0] <= 0) or (not positive and array[0] < 0):
        raise ValueError(f"{name} has an invalid lower endpoint.")
    return array


def _vector(value: object, name: str) -> NDArray[np.float64]:
    array = _real_array(value, name)
    if array.shape != (3,):
        raise ValueError(f"{name} must have shape (3,).")
    return array


def _axis_scales(value: object, name: str) -> NDArray[np.float64]:
    array = _vector(value, name)
    if np.any(array <= 0):
        raise ValueError(f"{name} must contain strictly positive values.")
    return array


def _check_mask(
    mask: object,
    name: str,
    shape: tuple[int, ...] | None = None,
) -> None:
    if (
        not isinstance(mask, np.ndarray)
        or mask.dtype != np.bool_
        or mask.ndim != 3
        or any(size == 0 for size in mask.shape)
    ):
        raise ValueError(f"{name} must be a nonempty three-dimensional boolean array.")
    if shape is not None and mask.shape != shape:
        raise ValueError(f"{name} must have shape {shape}.")


def _parse_parameters(section: Mapping[str, object]) -> _Parameters:
    _check_keys(section, {field.name for field in fields(_Parameters)}, "deposits")
    return _Parameters(
        radius_range_mm=_interval(
            section["radius_range_mm"], "deposits.radius_range_mm", positive=True
        ),
        center_depth_range_mm=_interval(
            section["center_depth_range_mm"],
            "deposits.center_depth_range_mm",
            positive=False,
        ),
        maximum_penetration_mm=_nonnegative(
            section["maximum_penetration_mm"], "deposits.maximum_penetration_mm"
        ),
        contact_radius_mm=_positive(
            section["contact_radius_mm"], "deposits.contact_radius_mm"
        ),
        lobules=_integer(section["lobules"], "deposits.lobules", 0),
        lobule_scale_range=_interval(
            section["lobule_scale_range"], "deposits.lobule_scale_range", positive=True
        ),
        axis_scale_range=_interval(
            section["axis_scale_range"], "deposits.axis_scale_range", positive=True
        ),
        jitter_fraction=_nonnegative(
            section["jitter_fraction"], "deposits.jitter_fraction"
        ),
        main_axis_scales=_axis_scales(
            section["main_axis_scales"], "deposits.main_axis_scales"
        ),
        minimum_voxels=_integer(
            section["minimum_voxels"], "deposits.minimum_voxels", 1
        ),
        minimum_contact_voxels=_integer(
            section["minimum_contact_voxels"], "deposits.minimum_contact_voxels", 0
        ),
    )

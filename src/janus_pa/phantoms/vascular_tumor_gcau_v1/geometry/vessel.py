"""Generate the vascular geometry of the ``vascular_tumor_gcau_v1`` phantom.

The geometric rules follow ``generateVenousNetwork3D.m``: generation-dependent
lengths, randomly curved centerlines, binary Murray-radius branching, boundary
termination, and voxelization as a union of spheres along each centerline.

``generate_vascular_network`` receives the already-loaded ``[grid]`` and
``[vessels]`` sections of ``parameters.toml``. It performs no file I/O, plotting,
or automatic execution. Experimental values have no defaults in this module.

Coordinate convention
---------------------
Array axes and coordinate columns both follow (x, y, z), with shape (Nx, Ny, Nz).
Centerlines use continuous, zero-based voxel coordinates, not integer indices.
Physical positions in millimeters are ``position_vox * voxel_size_mm``. There
is no half-voxel offset. Tree IDs and parent indices are zero-based; generation
numbers start at one, as in the MATLAB model.

Scope and reproducibility
-------------------------
Each tree has a local NumPy generator initialized with ``seed + tree_id``.
Reproducibility is intended within the same code and numerical environment,
not across MATLAB and Python or arbitrary NumPy versions. The model does not
resolve blood flow, prevent branch collisions, repair intersections, or enforce
partial-volume occupancy. Its angular perturbation is defined per tracing step,
not per unit length.
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping
from copy import deepcopy
from dataclasses import dataclass, fields
from math import ceil, isfinite, pi
from numbers import Integral, Real

import numpy as np
from numpy.typing import NDArray

__all__ = ["VascularGeometry", "VesselSegment", "generate_vascular_network"]

# Fixed rules from the MATLAB algorithm, not additional configuration defaults.
_MINIMUM_LENGTH_SCALE = 0.60
_BRANCH_ANGLE_LIMITS_DEG = (10.0, 55.0)
_MINIMUM_GRID_DIMENSION = 16


@dataclass(slots=True, eq=False)
class VesselSegment:
    """One accepted centerline and its constant tube radius.

    ``parent_index`` indexes ``VascularGeometry.segments``; roots use ``None``.
    ``length_mm`` is the actual polyline length, which can be shorter than the
    sampled target length. ``hit_boundary`` records termination before a step
    would leave the permitted centerline region. The centerline is an (N, 3)
    float64 array, including the start point, with N >= 2.
    """

    tree_id: int
    parent_index: int | None
    generation: int
    radius_mm: float
    length_mm: float
    centerline_vox: NDArray[np.float64]
    hit_boundary: bool


@dataclass(slots=True, eq=False)
class VascularGeometry:
    """Vascular mask, segment metadata, and the configuration used to build them.

    ``vessel_mask`` is a boolean (Nx, Ny, Nz) array. ``parameters`` is a deep
    copy of the two input sections; changing the caller's dictionaries cannot
    modify it. Arrays are writable and owned by this result. Treat them as
    unchanged when passing the geometry to later stages.

    Topological parentage describes the generated trees, not connectivity
    inferred from the mask: geometric crossings can merge unrelated branches.
    """

    vessel_mask: NDArray[np.bool_]
    segments: tuple[VesselSegment, ...]
    root_positions_vox: NDArray[np.float64]
    voxel_size_mm: float
    parameters: dict[str, dict[str, object]]

    @property
    def root_positions_mm(self) -> NDArray[np.float64]:
        """Return root positions in millimeters, without a half-voxel offset."""
        return self.root_positions_vox * self.voxel_size_mm

    @property
    def number_of_segments(self) -> int:
        """Number of accepted segments, not connected components of the mask."""
        return len(self.segments)

    @property
    def number_of_vessel_voxels(self) -> int:
        """Number of occupied voxels in the union of all vascular segments."""
        return int(np.count_nonzero(self.vessel_mask))

    @property
    def vessel_volume_mm3(self) -> float:
        """Binary-mask volume; overlapping spheres or tubes are counted once."""
        return self.number_of_vessel_voxels * self.voxel_size_mm**3

    @property
    def minimum_radius_mm(self) -> float:
        """Smallest accepted segment radius, or zero for an empty network."""
        return min((s.radius_mm for s in self.segments), default=0.0)

    @property
    def maximum_radius_mm(self) -> float:
        """Largest accepted segment radius, or zero for an empty network."""
        return max((s.radius_mm for s in self.segments), default=0.0)


@dataclass(frozen=True, slots=True, eq=False)
class _Parameters:
    """Validated internal representation; every value comes from the inputs."""

    volume_size: tuple[int, int, int]
    voxel_size_mm: float
    seed: int
    root_position_fractions: NDArray[np.float64]
    root_directions: NDArray[np.float64]
    number_of_generations: int
    initial_length_mm: float
    length_decay: float
    length_jitter_fraction: float
    initial_radius_mm: float
    minimum_radius_mm: float
    murray_exponent: float
    flow_split_range: NDArray[np.float64]
    branch_angle_deg: float
    branch_angle_jitter_deg: float
    azimuth_jitter_deg: float
    curvature_std_deg: float
    integration_step_mm: float
    boundary_margin_mm: float


@dataclass(frozen=True, slots=True, eq=False)
class _Branch:
    """A branch awaiting tracing; this is not an accepted output segment."""

    start_vox: NDArray[np.float64]
    direction: NDArray[np.float64]
    radius_mm: float
    generation: int
    parent_index: int | None


def generate_vascular_network(
    grid_parameters: Mapping[str, object],
    vessel_parameters: Mapping[str, object],
) -> VascularGeometry:
    """Build a vascular network from the loaded grid and vessel parameters.

    Parameters
    ----------
    grid_parameters
        Complete ``[grid]`` section: ``volume_size`` and ``voxel_size_mm``.
    vessel_parameters
        Complete ``[vessels]`` section of the phantom's ``parameters.toml``.
        Missing keys, unknown keys, and invalid values are rejected. Neither
        input mapping is modified. Tumor and deposit sections are not consumed.

    Returns
    -------
    VascularGeometry
        Binary mask, accepted centerlines, radii, parentage, root positions,
        spatial step, and a snapshot of the input configuration. These are
        geometric outputs only; no tissue properties are assigned.

    Raises
    ------
    TypeError
        Either section is not a mapping.
    ValueError
        A parameter is missing, unknown, invalid, or places a root outside the
        permitted region for its radius and boundary margin.

    Notes
    -----
    Branches are visited depth-first using a stack of lazy child iterators.
    This retains the MATLAB parent/first-child-subtree/second-child ordering
    without depending on Python's recursion limit. The random-number stream
    itself is deliberately not matched to MATLAB.

    A branch is discarded if it has fewer than two accepted centerline points.
    It produces no children if it reaches the boundary or the generation limit.
    Children below ``minimum_radius_mm`` are skipped without adjusting their
    siblings' radii. No guarantees of graph isomorphism or raster connectivity
    with a particular MATLAB realization are made.
    """
    p = _parse_parameters(grid_parameters, vessel_parameters)
    shape_minus_one = np.asarray(p.volume_size, dtype=np.float64) - 1.0
    root_positions = p.root_position_fractions * shape_minus_one

    # Check all roots before allocating the volume or partially growing a tree.
    lower, upper = _centerline_bounds(p, p.initial_radius_mm)
    outside = np.any((root_positions < lower) | (root_positions > upper), axis=1)
    if np.any(outside):
        invalid_ids = np.flatnonzero(outside).tolist()
        raise ValueError(
            f"Root(s) {invalid_ids} violate the vascular boundary margin. "
            f"Allowed zero-based coordinates: {lower} <= position <= {upper}."
        )

    vessel_mask = np.zeros(p.volume_size, dtype=np.bool_)
    segments: list[VesselSegment] = []

    for tree_id, root in enumerate(root_positions):
        rng = np.random.default_rng(p.seed + tree_id)
        direction_row = 0 if len(p.root_directions) == 1 else tree_id
        root_branch = _Branch(
            start_vox=root.copy(),
            direction=_normalize(p.root_directions[direction_row]),
            radius_mm=p.initial_radius_mm,
            generation=1,
            parent_index=None,
        )
        stack: list[Iterator[_Branch]] = [iter((root_branch,))]

        while stack:
            branch = next(stack[-1], None)
            if branch is None:
                stack.pop()
                continue

            length_scale = max(
                _MINIMUM_LENGTH_SCALE,
                1.0 + p.length_jitter_fraction * rng.standard_normal(),
            )
            target_length_mm = (
                p.initial_length_mm
                * p.length_decay ** (branch.generation - 1)
                * length_scale
            )
            centerline, end_direction, hit_boundary = _trace_segment(
                branch, float(target_length_mm), p, rng
            )
            if len(centerline) < 2:
                continue

            actual_length_mm = float(
                np.linalg.norm(np.diff(centerline, axis=0), axis=1).sum()
                * p.voxel_size_mm
            )
            _rasterize_tube(
                vessel_mask, centerline, branch.radius_mm / p.voxel_size_mm
            )
            segment_index = len(segments)
            segments.append(
                VesselSegment(
                    tree_id=tree_id,
                    parent_index=branch.parent_index,
                    generation=branch.generation,
                    radius_mm=branch.radius_mm,
                    length_mm=actual_length_mm,
                    centerline_vox=centerline,
                    hit_boundary=hit_boundary,
                )
            )
            if hit_boundary or branch.generation >= p.number_of_generations:
                continue

            stack.append(
                _child_branches(
                    branch, segment_index, centerline[-1], end_direction, p, rng
                )
            )

    return VascularGeometry(
        vessel_mask=vessel_mask,
        segments=tuple(segments),
        root_positions_vox=root_positions,
        voxel_size_mm=p.voxel_size_mm,
        parameters={
            "grid": deepcopy(dict(grid_parameters)),
            "vessels": deepcopy(dict(vessel_parameters)),
        },
    )


def _child_branches(
    parent: _Branch,
    parent_index: int,
    start_vox: NDArray[np.float64],
    direction: NDArray[np.float64],
    p: _Parameters,
    rng: np.random.Generator,
) -> Iterator[_Branch]:
    """Yield eligible daughters, drawing each direction when it is requested."""
    split = float(rng.uniform(*p.flow_split_range))
    fractions = (split, 1.0 - split)
    base_azimuth = float(rng.uniform(0.0, 2.0 * pi))

    for child_id, fraction in enumerate(fractions):
        child_radius = parent.radius_mm * fraction ** (1.0 / p.murray_exponent)
        if child_radius < p.minimum_radius_mm:
            continue

        angle_deg = np.clip(
            p.branch_angle_deg + p.branch_angle_jitter_deg * rng.standard_normal(),
            *_BRANCH_ANGLE_LIMITS_DEG,
        )
        azimuth = (
            base_azimuth
            + pi * child_id
            + np.deg2rad(p.azimuth_jitter_deg) * rng.standard_normal()
        )
        yield _Branch(
            start_vox=start_vox.copy(),
            direction=_direction_on_cone(
                direction, float(np.deg2rad(angle_deg)), float(azimuth)
            ),
            radius_mm=float(child_radius),
            generation=parent.generation + 1,
            parent_index=parent_index,
        )


def _centerline_bounds(
    p: _Parameters, radius_mm: float
) -> tuple[float, NDArray[np.float64]]:
    """Translate MATLAB's inclusive centerline bounds to zero-based coordinates."""
    margin_vox = max(
        p.boundary_margin_mm / p.voxel_size_mm,
        radius_mm / p.voxel_size_mm + 1.0,
    )
    upper = np.asarray(p.volume_size, dtype=np.float64) - 1.0 - margin_vox
    return margin_vox, upper


def _trace_segment(
    branch: _Branch,
    length_mm: float,
    p: _Parameters,
    rng: np.random.Generator,
) -> tuple[NDArray[np.float64], NDArray[np.float64], bool]:
    """Trace equal-length steps with a random angular perturbation at each step."""
    if not isfinite(length_mm) or length_mm <= 0:
        raise ValueError("The derived segment length must be finite and positive.")
    step_ratio = length_mm / p.integration_step_mm
    length_vox = length_mm / p.voxel_size_mm
    if not isfinite(step_ratio) or not isfinite(length_vox):
        raise ValueError("Segment length divided by the spatial step is not finite.")
    number_of_steps = max(2, ceil(step_ratio))
    step_vox = length_vox / number_of_steps
    lower, upper = _centerline_bounds(p, branch.radius_mm)

    current_position = branch.start_vox.copy()
    current_direction = _normalize(branch.direction)
    if np.any(current_position < lower) or np.any(current_position > upper):
        raise ValueError("A branch starts outside its permitted centerline region.")

    points = np.empty((number_of_steps + 1, 3), dtype=np.float64)
    points[0] = current_position
    count = 1
    hit_boundary = False
    curvature_std_rad = float(np.deg2rad(p.curvature_std_deg))

    for _ in range(number_of_steps):
        angle = curvature_std_rad * rng.standard_normal()
        azimuth = float(rng.uniform(0.0, 2.0 * pi))
        current_direction = _direction_on_cone(current_direction, angle, azimuth)
        candidate = current_position + step_vox * current_direction
        if np.any(candidate < lower) or np.any(candidate > upper):
            hit_boundary = True
            break
        current_position = candidate
        points[count] = current_position
        count += 1

    # Copy the used rows so a truncated branch does not retain unused capacity.
    return points[:count].copy(), current_direction, hit_boundary


def _rasterize_tube(
    mask: NDArray[np.bool_],
    centerline_vox: NDArray[np.float64],
    radius_vox: float,
) -> None:
    """Add a union of sampled spheres in place, using small local voxel blocks.

    This is the original sampled-sphere construction, not a distance-to-polyline
    or continuous-cylinder replacement. Broadcasted coordinate vectors avoid
    allocating three dense coordinate grids for the whole volume.
    """
    last_index = np.asarray(mask.shape) - 1
    radius_squared = radius_vox**2

    for center in centerline_vox:
        lower = np.maximum(0, np.floor(center - radius_vox)).astype(np.intp)
        upper = np.minimum(last_index, np.ceil(center + radius_vox)).astype(np.intp)
        if np.any(lower > upper):
            continue

        dx = np.arange(lower[0], upper[0] + 1, dtype=np.float64) - center[0]
        dy = np.arange(lower[1], upper[1] + 1, dtype=np.float64) - center[1]
        dz = np.arange(lower[2], upper[2] + 1, dtype=np.float64) - center[2]
        inside = (
            dx[:, None, None] ** 2
            + dy[None, :, None] ** 2
            + dz[None, None, :] ** 2
            <= radius_squared
        )
        block = tuple(
            slice(int(lo), int(hi) + 1)
            for lo, hi in zip(lower, upper, strict=True)
        )
        mask[block] |= inside


def _normalize(vector: NDArray[np.float64]) -> NDArray[np.float64]:
    """Return a unit vector; scaling avoids overflow for large finite inputs."""
    scale = float(np.max(np.abs(vector)))
    if not isfinite(scale) or scale == 0:
        raise ValueError("Cannot normalize a zero or non-finite direction.")
    scaled = vector / scale
    return scaled / np.linalg.norm(scaled)


def _direction_on_cone(
    direction: NDArray[np.float64], angle_rad: float, azimuth_rad: float
) -> NDArray[np.float64]:
    """Rotate a direction using the same perpendicular-basis rule as MATLAB."""
    direction = _normalize(direction)
    reference = np.array([0.0, 0.0, 1.0])
    if abs(float(np.dot(direction, reference))) > 0.90:
        reference = np.array([0.0, 1.0, 0.0])
    basis_u = _normalize(np.cross(direction, reference))
    basis_v = _normalize(np.cross(direction, basis_u))
    result = np.cos(angle_rad) * direction + np.sin(angle_rad) * (
        np.cos(azimuth_rad) * basis_u + np.sin(azimuth_rad) * basis_v
    )
    return _normalize(result)


def _check_keys(section: Mapping[str, object], expected: set[str], name: str) -> None:
    """Reject missing or misspelled fields instead of silently using defaults."""
    if not isinstance(section, Mapping):
        raise TypeError(f"[{name}] must be a mapping, such as a loaded TOML table.")
    if any(not isinstance(key, str) for key in section):
        raise ValueError(f"[{name}] keys must be strings.")
    missing = expected - section.keys()
    unknown = section.keys() - expected
    if missing or unknown:
        raise ValueError(
            f"Invalid [{name}] keys: missing={sorted(missing)}, "
            f"unknown={sorted(unknown)}."
        )


def _integer(value: object, name: str, minimum: int) -> int:
    """Require an integer, explicitly excluding booleans and rounded floats."""
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Integral):
        raise ValueError(f"{name} must be an integer >= {minimum}.")
    if int(value) < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}.")
    return int(value)


def _real(value: object, name: str) -> float:
    """Require a finite real scalar without accepting strings or booleans."""
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
        raise ValueError(f"{name} must be a finite real number.")
    try:
        result = float(value)
    except (OverflowError, ValueError) as exc:
        raise ValueError(f"{name} cannot be represented as a finite float.") from exc
    if not isfinite(result):
        raise ValueError(f"{name} must be finite.")
    return result


def _real_array(value: object, name: str) -> NDArray[np.float64]:
    """Copy a rectangular real numeric array, rejecting non-finite entries."""
    try:
        raw = np.asarray(value)
        if raw.dtype.kind not in "iuf":
            raise ValueError("Expected real numeric entries.")
        array = np.array(raw, dtype=np.float64, copy=True)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be a rectangular real numeric array.") from exc
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must contain only finite values.")
    return array


def _parse_parameters(
    grid: Mapping[str, object], vessels: Mapping[str, object]
) -> _Parameters:
    """Read exactly the current TOML schema and validate before generation."""
    grid_keys = {"volume_size", "voxel_size_mm"}
    vessel_keys = {field.name for field in fields(_Parameters)} - grid_keys
    _check_keys(grid, grid_keys, "grid")
    _check_keys(vessels, vessel_keys, "vessels")

    size = grid["volume_size"]
    if (
        not isinstance(size, (list, tuple, np.ndarray))
        or (isinstance(size, np.ndarray) and size.ndim != 1)
        or len(size) != 3
    ):
        raise ValueError(
            "grid.volume_size must contain exactly three integer dimensions."
        )
    nx, ny, nz = (
        _integer(value, "grid.volume_size", _MINIMUM_GRID_DIMENSION) for value in size
    )
    p = _Parameters(
        volume_size=(nx, ny, nz),
        voxel_size_mm=_real(grid["voxel_size_mm"], "grid.voxel_size_mm"),
        seed=_integer(vessels["seed"], "vessels.seed", 0),
        root_position_fractions=_real_array(
            vessels["root_position_fractions"], "vessels.root_position_fractions"
        ),
        root_directions=_real_array(
            vessels["root_directions"], "vessels.root_directions"
        ),
        number_of_generations=_integer(
            vessels["number_of_generations"], "vessels.number_of_generations", 1
        ),
        initial_length_mm=_real(
            vessels["initial_length_mm"], "vessels.initial_length_mm"
        ),
        length_decay=_real(vessels["length_decay"], "vessels.length_decay"),
        length_jitter_fraction=_real(
            vessels["length_jitter_fraction"], "vessels.length_jitter_fraction"
        ),
        initial_radius_mm=_real(
            vessels["initial_radius_mm"], "vessels.initial_radius_mm"
        ),
        minimum_radius_mm=_real(
            vessels["minimum_radius_mm"], "vessels.minimum_radius_mm"
        ),
        murray_exponent=_real(vessels["murray_exponent"], "vessels.murray_exponent"),
        flow_split_range=_real_array(
            vessels["flow_split_range"], "vessels.flow_split_range"
        ),
        branch_angle_deg=_real(vessels["branch_angle_deg"], "vessels.branch_angle_deg"),
        branch_angle_jitter_deg=_real(
            vessels["branch_angle_jitter_deg"], "vessels.branch_angle_jitter_deg"
        ),
        azimuth_jitter_deg=_real(
            vessels["azimuth_jitter_deg"], "vessels.azimuth_jitter_deg"
        ),
        curvature_std_deg=_real(
            vessels["curvature_std_deg"], "vessels.curvature_std_deg"
        ),
        integration_step_mm=_real(
            vessels["integration_step_mm"], "vessels.integration_step_mm"
        ),
        boundary_margin_mm=_real(
            vessels["boundary_margin_mm"], "vessels.boundary_margin_mm"
        ),
    )

    for name in (
        "voxel_size_mm",
        "initial_length_mm",
        "initial_radius_mm",
        "minimum_radius_mm",
        "murray_exponent",
        "integration_step_mm",
    ):
        if getattr(p, name) <= 0:
            raise ValueError(f"{name} must be strictly positive.")
    for name in (
        "length_jitter_fraction",
        "branch_angle_jitter_deg",
        "azimuth_jitter_deg",
        "curvature_std_deg",
        "boundary_margin_mm",
    ):
        if getattr(p, name) < 0:
            raise ValueError(f"{name} must be nonnegative.")
    if not 0.0 < p.length_decay <= 1.0:
        raise ValueError("vessels.length_decay must lie in (0, 1].")
    if p.minimum_radius_mm > p.initial_radius_mm:
        raise ValueError("minimum_radius_mm must not exceed initial_radius_mm.")
    if p.flow_split_range.shape != (2,) or not (
        0.0 < p.flow_split_range[0] < p.flow_split_range[1] < 1.0
    ):
        raise ValueError("vessels.flow_split_range must satisfy 0 < low < high < 1.")

    roots = p.root_position_fractions
    directions = p.root_directions
    if roots.ndim != 2 or roots.shape[1] != 3 or roots.shape[0] == 0:
        raise ValueError(
            "root_position_fractions must have shape (number_of_trees, 3)."
        )
    if np.any((roots < 0) | (roots > 1)):
        raise ValueError("root_position_fractions must lie in [0, 1].")
    if directions.ndim != 2 or directions.shape[1] != 3:
        raise ValueError(
            "root_directions must have shape (1, 3) or (number_of_trees, 3)."
        )
    if len(directions) not in (1, len(roots)):
        raise ValueError("root_directions must have one row or one row per tree.")
    if np.any(np.max(np.abs(directions), axis=1) == 0):
        raise ValueError("root_directions must not contain zero vectors.")
    return p

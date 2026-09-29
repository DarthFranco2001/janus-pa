"""Generate perivascular tumors coupled to GC-AuNP deposits.

The geometry and acceptance order follow ``addPerivascularTumors3D.m``.
``generate_perivascular_tumors`` receives ``VascularGeometry`` from ``vessel.py``
and the already-loaded ``[tumors]`` and ``[deposits]`` TOML tables. A single local
NumPy generator drives both parts of every attempt. Neither mask nor the list
of accepted anchors changes until BOTH candidates pass their checks.

Arrays and coordinate columns follow (x, y, z). Positions and segment IDs are
zero-based; generations start at one. Physical positions are voxel coordinates
times the vascular geometry's voxel size, without a half-voxel offset.

No configuration defaults, file I/O, plotting, or tissue properties are defined
here. Constants are fixed MATLAB rules. Reproducibility has the same scope as
``vessel.py``: a fixed Python/NumPy environment, not identical MATLAB samples.
The algorithm does not repair connectivity or guarantee one connected component
per placement. Deposits may overlap within permitted tumor overlap.
"""

from __future__ import annotations

from collections.abc import Mapping
from copy import deepcopy
from dataclasses import dataclass, fields
from math import ceil, floor, isfinite

import numpy as np
from numpy.typing import NDArray
from scipy.ndimage import binary_dilation

from . import deposition
from .deposition import (
    _MINIMUM_DEPTH_VOX,
    _axis_scales,
    _build_amorphous_mass,
    _check_mask,
    _interval,
    _nonnegative,
    _perpendicular_basis,
    _positive,
    _random_in_range,
    _rasterize_sphere,
    _restrict_to_slab,
)
from .vessel import (
    VascularGeometry,
    _check_keys,
    _integer,
    _normalize,
    _real,
    _real_array,
)

__all__ = [
    "TumorCandidate",
    "TumorGeometry",
    "TumorZone",
    "VesselCandidate",
    "collect_vessel_candidates",
    "generate_perivascular_tumors",
    "generate_tumor_candidate",
]

_DIRECTION_TOLERANCE = 1e-12
_BRIDGE_RADIUS_STEP_FRACTION = 0.6
_MINIMUM_BRIDGE_STEP_VOX = 0.5


@dataclass(slots=True, eq=False)
class VesselCandidate:
    """An eligible centerline anchor; segment_index indexes vascular.segments."""

    segment_index: int
    generation: int
    position_vox: NDArray[np.float64]
    tangent: NDArray[np.float64]
    radius_mm: float


@dataclass(slots=True, eq=False)
class TumorCandidate:
    """A valid tumor proposal, still awaiting a valid deposit before acceptance."""

    tumor_mask: NDArray[np.bool_]
    segment_index: int
    generation: int
    vessel_center_vox: NDArray[np.float64]
    vessel_radius_mm: float
    wall_point_vox: NDArray[np.float64]
    outward_direction: NDArray[np.float64]
    center_vox: NDArray[np.float64]
    radius_mm: float
    contact_voxels: int
    voxel_size_mm: float

    @property
    def center_mm(self) -> NDArray[np.float64]:
        """Nominal tumor center in millimeters."""
        return self.center_vox * self.voxel_size_mm

    @property
    def volume_mm3(self) -> float:
        """Candidate volume after vascular exclusion and clipping."""
        return int(np.count_nonzero(self.tumor_mask)) * self.voxel_size_mm**3


@dataclass(slots=True, eq=False)
class TumorZone:
    """Metadata for one accepted tumor/deposit pair, matching MATLAB's zones.

    ``contact_voxels`` refers to the DEPOSIT's vascular contact, as in MATLAB.
    Volumes describe the individual candidates; their sum can exceed the union
    volume because the allowed overlap is preserved. No per-zone full-volume
    masks are retained. All positions are nominal construction coordinates.
    """

    segment_index: int
    generation: int
    vessel_center_vox: NDArray[np.float64]
    wall_point_vox: NDArray[np.float64]
    outward_direction: NDArray[np.float64]
    vessel_radius_mm: float
    tumor_center_vox: NDArray[np.float64]
    tumor_radius_mm: float
    deposition_center_vox: NDArray[np.float64]
    deposition_radius_mm: float
    tumor_volume_mm3: float
    deposition_volume_mm3: float
    contact_voxels: int
    voxel_size_mm: float

    @property
    def vessel_center_mm(self) -> NDArray[np.float64]:
        return self.vessel_center_vox * self.voxel_size_mm

    @property
    def wall_point_mm(self) -> NDArray[np.float64]:
        return self.wall_point_vox * self.voxel_size_mm

    @property
    def tumor_center_mm(self) -> NDArray[np.float64]:
        return self.tumor_center_vox * self.voxel_size_mm

    @property
    def deposition_center_mm(self) -> NDArray[np.float64]:
        return self.deposition_center_vox * self.voxel_size_mm


@dataclass(slots=True, eq=False)
class TumorGeometry:
    """Accepted union masks, placement metadata, and copied configuration.

    ``tumor_mask`` includes deposit voxels and excludes blood. The boolean
    ``deposition_mask`` is a subset of ``tumor_mask``. ``vessel_contact_mask``
    is the deposit union intersected with the outer vascular neighborhood.
    Result arrays are writable and owned by this result; input arrays are never
    modified. ``parameters`` snapshots the grid, tumor, and deposit tables.
    """

    tumor_mask: NDArray[np.bool_]
    deposition_mask: NDArray[np.bool_]
    vessel_contact_mask: NDArray[np.bool_]
    zones: tuple[TumorZone, ...]
    placement_attempts: int
    voxel_size_mm: float
    seed: int
    parameters: dict[str, dict[str, object]]

    @property
    def placed_tumors(self) -> int:
        """Number of accepted pairs, not connected components."""
        return len(self.zones)

    @property
    def tumor_volume_mm3(self) -> float:
        """Union volume, counting overlapping tumor voxels once."""
        return int(np.count_nonzero(self.tumor_mask)) * self.voxel_size_mm**3

    @property
    def deposition_volume_mm3(self) -> float:
        """Union volume, counting overlapping deposit voxels once."""
        return int(np.count_nonzero(self.deposition_mask)) * self.voxel_size_mm**3


@dataclass(frozen=True, slots=True, eq=False)
class _Parameters:
    seed: int
    number_of_tumors: int
    minimum_generation: int
    maximum_generation: int
    minimum_vessel_radius_mm: float
    candidate_spacing_mm: float
    minimum_anchor_distance_mm: float
    maximum_placement_attempts: int
    boundary_margin_mm: float
    maximum_overlap_fraction: float
    wall_offset_vox: float
    radius_range_mm: NDArray[np.float64]
    center_offset_fraction: float
    attachment_radius_mm: float
    lobules: int
    lobule_scale_range: NDArray[np.float64]
    axis_scale_range: NDArray[np.float64]
    jitter_fraction: float
    main_axis_scales: NDArray[np.float64]
    minimum_voxels: int
    minimum_contact_voxels: int


def generate_perivascular_tumors(
    vascular: VascularGeometry,
    tumor_parameters: Mapping[str, object],
    deposit_parameters: Mapping[str, object],
) -> TumorGeometry:
    """Place every requested tumor with a valid deposit using one shared stream.

    Parameters
    ----------
    vascular
        Output of ``generate_vascular_network``. Its mask, centerlines, and
        isotropic voxel size are used directly, without regenerating vessels.
    tumor_parameters, deposit_parameters
        Complete ``[tumors]`` and ``[deposits]`` tables from ``parameters.toml``.
        Missing, unknown, and invalid values are rejected before placement.

    Returns
    -------
    TumorGeometry
        Both union masks, vascular contact, accepted zones, total attempts,
        and a deep configuration snapshot. Input objects are not modified.

    Raises
    ------
    TypeError
        The vascular object or parameter mapping has the wrong type.
    ValueError
        Configuration or input geometry is invalid.
    RuntimeError
        There are no eligible anchors, or the total attempt budget expires
        before all pairs can be placed. No partial result is returned.

    Notes
    -----
    Selection is uniform over sampled anchor points, with replacement. Rejected
    anchors consume an attempt. A failed tumor skips deposit generation; a
    failed deposit discards its tumor. The same stream continues after either
    rejection. These details preserve the MATLAB control flow.
    """
    p = _parse_parameters(tumor_parameters)
    deposit_p = deposition._parse_parameters(deposit_parameters)
    _check_vascular(vascular)
    candidates = _collect_candidates(vascular, p)
    if not candidates:
        raise RuntimeError("No eligible vascular centerline candidates were found.")

    shape = vascular.vessel_mask.shape
    step = vascular.voxel_size_mm
    shell = _vessel_outer_shell(vascular.vessel_mask)
    tumor_mask = np.zeros(shape, dtype=np.bool_)
    deposit_mask = np.zeros(shape, dtype=np.bool_)
    accepted_anchors = np.empty((p.number_of_tumors, 3), dtype=np.float64)
    zones: list[TumorZone] = []
    attempts = 0
    rng = np.random.default_rng(p.seed)

    while len(zones) < p.number_of_tumors and attempts < p.maximum_placement_attempts:
        attempts += 1
        anchor = candidates[int(rng.integers(len(candidates)))]
        tumor = _generate_candidate(
            vascular, anchor, tumor_mask, accepted_anchors[: len(zones)], shell, p, rng
        )
        if tumor is None:
            continue
        deposit = deposition._generate_candidate(
            tumor.tumor_mask,
            tumor.wall_point_vox,
            tumor.outward_direction,
            shell,
            step,
            deposit_p,
            rng,
        )
        if deposit is None:
            continue

        # Commit the pair only after both validation blocks have succeeded.
        accepted_anchors[len(zones)] = tumor.vessel_center_vox
        tumor_mask |= tumor.tumor_mask
        deposit_mask |= deposit.deposition_mask
        zones.append(
            TumorZone(
                segment_index=tumor.segment_index,
                generation=tumor.generation,
                vessel_center_vox=tumor.vessel_center_vox.copy(),
                wall_point_vox=tumor.wall_point_vox.copy(),
                outward_direction=tumor.outward_direction.copy(),
                vessel_radius_mm=tumor.vessel_radius_mm,
                tumor_center_vox=tumor.center_vox.copy(),
                tumor_radius_mm=tumor.radius_mm,
                deposition_center_vox=deposit.center_vox.copy(),
                deposition_radius_mm=deposit.radius_mm,
                tumor_volume_mm3=tumor.volume_mm3,
                deposition_volume_mm3=deposit.volume_mm3,
                contact_voxels=deposit.contact_voxels,
                voxel_size_mm=step,
            )
        )

    if len(zones) < p.number_of_tumors:
        raise RuntimeError(
            f"Only {len(zones)} of {p.number_of_tumors} tumor/deposit pairs could "
            f"be placed in {attempts} attempts. Consider reducing "
            "minimum_anchor_distance_mm or tumor radii in parameters.toml."
        )
    return TumorGeometry(
        tumor_mask=tumor_mask,
        deposition_mask=deposit_mask,
        vessel_contact_mask=deposit_mask & shell,
        zones=tuple(zones),
        placement_attempts=attempts,
        voxel_size_mm=step,
        seed=p.seed,
        parameters={
            "grid": deepcopy(dict(vascular.parameters["grid"])),
            "tumors": deepcopy(dict(tumor_parameters)),
            "deposits": deepcopy(dict(deposit_parameters)),
        },
    )


def collect_vessel_candidates(
    vascular: VascularGeometry,
    tumor_parameters: Mapping[str, object],
) -> tuple[VesselCandidate, ...]:
    """Collect eligible centerline anchors in MATLAB segment/sample order.

    This performs no random sampling and does not modify the vascular geometry.
    It returns an empty tuple when no segments qualify. The full placement
    function treats that condition as an error, as MATLAB does.
    """
    p = _parse_parameters(tumor_parameters)
    _check_vascular(vascular)
    return _collect_candidates(vascular, p)


def _collect_candidates(
    vascular: VascularGeometry, p: _Parameters
) -> tuple[VesselCandidate, ...]:
    candidates: list[VesselCandidate] = []
    upper = np.asarray(vascular.vessel_mask.shape) - 2
    for segment_index, segment in enumerate(vascular.segments):
        if (
            segment.generation < p.minimum_generation
            or segment.generation > p.maximum_generation
            or segment.radius_mm < p.minimum_vessel_radius_mm
        ):
            continue
        points = segment.centerline_vox
        if len(points) < 5:
            continue
        spacing = (
            float(np.median(np.linalg.norm(np.diff(points, axis=0), axis=1)))
            * vascular.voxel_size_mm
        )
        if not isfinite(spacing) or spacing <= 0:
            raise ValueError(
                "Eligible centerlines must have positive median sample spacing."
            )
        # MATLAB round uses half away from zero; Python round uses ties to even.
        index_step = max(1, floor(p.candidate_spacing_mm / spacing + 0.5))
        for point_index in range(2, len(points) - 2, index_step):
            position = points[point_index]
            tangent = points[point_index + 2] - points[point_index - 2]
            norm = float(np.linalg.norm(tangent))
            if norm < _DIRECTION_TOLERANCE:
                continue
            # MATLAB 2 <= position <= size - 1, translated to zero-based voxels.
            if np.any(position < 1) or np.any(position > upper):
                continue
            candidates.append(
                VesselCandidate(
                    segment_index,
                    segment.generation,
                    position.copy(),
                    tangent / norm,
                    segment.radius_mm,
                )
            )
    return tuple(candidates)


def generate_tumor_candidate(
    vascular: VascularGeometry,
    anchor: VesselCandidate,
    accepted_tumor_mask: NDArray[np.bool_],
    accepted_anchor_positions_vox: NDArray[np.float64],
    vessel_outer_shell: NDArray[np.bool_],
    tumor_parameters: Mapping[str, object],
    rng: np.random.Generator,
) -> TumorCandidate | None:
    """Propose one tumor at an anchor returned by ``collect_vessel_candidates``.

    Supply the accepted tumor union and accepted VASCULAR anchors (shape (N, 3),
    including (0, 3) when empty). ``vessel_outer_shell`` is the 3x3x3 dilation
    of the vascular mask with the blood voxels removed. Inputs remain unchanged;
    only ``rng`` advances. Separation failures draw no geometry random numbers.

    ``None`` means this attempt failed. A returned proposal MUST still receive
    a valid deposit from the same stream before either mask or anchor is added
    to global state. ``generate_perivascular_tumors`` handles this automatically.
    """
    p = _parse_parameters(tumor_parameters)
    _check_vascular(vascular)
    shape = vascular.vessel_mask.shape
    _check_mask(accepted_tumor_mask, "accepted_tumor_mask", shape)
    _check_mask(vessel_outer_shell, "vessel_outer_shell", shape)
    centers = _real_array(
        accepted_anchor_positions_vox, "accepted_anchor_positions_vox"
    )
    if centers.ndim != 2 or centers.shape[1] != 3:
        raise ValueError("accepted_anchor_positions_vox must have shape (N, 3).")
    if not isinstance(anchor, VesselCandidate):
        raise TypeError("anchor must come from collect_vessel_candidates.")
    if not isinstance(rng, np.random.Generator):
        raise TypeError("rng must be a numpy.random.Generator shared with deposits.")
    return _generate_candidate(
        vascular, anchor, accepted_tumor_mask, centers, vessel_outer_shell, p, rng
    )


def _generate_candidate(
    vascular: VascularGeometry,
    anchor: VesselCandidate,
    accepted_mask: NDArray[np.bool_],
    accepted_anchors: NDArray[np.float64],
    shell: NDArray[np.bool_],
    p: _Parameters,
    rng: np.random.Generator,
) -> TumorCandidate | None:
    step = vascular.voxel_size_mm
    position = anchor.position_vox
    if len(accepted_anchors):
        distances = np.linalg.norm(accepted_anchors - position, axis=1) * step
        if np.any(distances < p.minimum_anchor_distance_mm):
            return None
    tangent = _normalize(anchor.tangent)
    random_vector = rng.standard_normal(3)
    direction = random_vector - np.dot(random_vector, tangent) * tangent
    if np.linalg.norm(direction) < _DIRECTION_TOLERANCE:
        direction, _ = _perpendicular_basis(tangent)
    else:
        direction = _normalize(direction)
    shape = vascular.vessel_mask.shape
    if _boundary_clearance(position, -direction, shape) > _boundary_clearance(
        position, direction, shape
    ):
        direction = -direction

    radius_mm = _random_in_range(rng, p.radius_range_mm)
    radius_vox = radius_mm / step
    wall = position + (anchor.radius_mm / step + p.wall_offset_vox) * direction
    center = wall + p.center_offset_fraction * radius_vox * direction
    mask = _build_amorphous_mass(
        shape,
        center,
        direction,
        radius_vox,
        p.lobules,
        p.lobule_scale_range,
        p.axis_scale_range,
        p.jitter_fraction,
        p.main_axis_scales,
        rng,
    )
    _add_bridge(mask, wall, center, p.attachment_radius_mm / step)
    mask &= ~vascular.vessel_mask
    _restrict_to_slab(mask, wall, direction, _MINIMUM_DEPTH_VOX, np.inf)
    if _touches_boundary(mask, p.boundary_margin_mm / step):
        return None
    count = int(np.count_nonzero(mask))
    if count < p.minimum_voxels:
        return None
    contact = int(np.count_nonzero(mask & shell))
    if contact < p.minimum_contact_voxels:
        return None
    overlap = np.count_nonzero(mask & accepted_mask) / count
    if overlap > p.maximum_overlap_fraction:
        return None
    return TumorCandidate(
        mask,
        anchor.segment_index,
        anchor.generation,
        position.copy(),
        anchor.radius_mm,
        wall,
        direction,
        center,
        radius_mm,
        contact,
        step,
    )


def _vessel_outer_shell(vessel_mask: NDArray[np.bool_]) -> NDArray[np.bool_]:
    """Equivalent to convn(double(mask), ones(3,3,3), 'same') > 0, excluding blood."""
    return (
        binary_dilation(
            vessel_mask,
            structure=np.ones((3, 3, 3), dtype=np.bool_),
            iterations=1,
            border_value=0,
        )
        & ~vessel_mask
    )


def _boundary_clearance(
    position: NDArray[np.float64],
    direction: NDArray[np.float64],
    shape: tuple[int, int, int],
) -> float:
    distances = np.full(3, np.inf)
    for dimension in range(3):
        if direction[dimension] > 0:
            distances[dimension] = (
                shape[dimension] - 1 - position[dimension]
            ) / direction[dimension]
        elif direction[dimension] < 0:
            distances[dimension] = -position[dimension] / direction[dimension]
    return float(np.min(distances))


def _add_bridge(
    mask: NDArray[np.bool_],
    start: NDArray[np.float64],
    end: NDArray[np.float64],
    radius_vox: float,
) -> None:
    distance = float(np.linalg.norm(end - start))
    spacing = max(_BRIDGE_RADIUS_STEP_FRACTION * radius_vox, _MINIMUM_BRIDGE_STEP_VOX)
    count = max(2, ceil(distance / spacing))
    for fraction in np.linspace(0.0, 1.0, count):
        _rasterize_sphere(mask, start + fraction * (end - start), radius_vox)


def _touches_boundary(mask: NDArray[np.bool_], margin_vox: float) -> bool:
    margin = max(1, ceil(margin_vox))
    for axis in range(3):
        lower = [slice(None)] * 3
        upper = [slice(None)] * 3
        lower[axis] = slice(0, margin)
        upper[axis] = slice(max(0, mask.shape[axis] - margin), None)
        if np.any(mask[tuple(lower)]) or np.any(mask[tuple(upper)]):
            return True
    return False


def _check_vascular(vascular: VascularGeometry) -> None:
    """Validate the geometry interface without modifying caller-owned arrays."""
    if not isinstance(vascular, VascularGeometry):
        raise TypeError("vascular must be a VascularGeometry from vessel.py.")
    _check_mask(vascular.vessel_mask, "vascular.vessel_mask")
    _positive(vascular.voxel_size_mm, "vascular.voxel_size_mm")
    grid = vascular.parameters["grid"]
    if (
        tuple(grid["volume_size"]) != vascular.vessel_mask.shape
        or grid["voxel_size_mm"] != vascular.voxel_size_mm
    ):
        raise ValueError("Vascular geometry and its grid parameters are inconsistent.")
    for segment in vascular.segments:
        points = segment.centerline_vox
        if (
            not isinstance(points, np.ndarray)
            or points.ndim != 2
            or points.shape[1] != 3
            or points.dtype.kind not in "iuf"
            or not np.all(np.isfinite(points))
        ):
            raise ValueError("Every centerline must be a finite real (N, 3) array.")
        _positive(segment.radius_mm, "segment.radius_mm")
        _integer(segment.generation, "segment.generation", 1)


def _parse_parameters(section: Mapping[str, object]) -> _Parameters:
    _check_keys(section, {field.name for field in fields(_Parameters)}, "tumors")
    p = _Parameters(
        seed=_integer(section["seed"], "tumors.seed", 0),
        number_of_tumors=_integer(
            section["number_of_tumors"], "tumors.number_of_tumors", 0
        ),
        minimum_generation=_integer(
            section["minimum_generation"], "tumors.minimum_generation", 1
        ),
        maximum_generation=_integer(
            section["maximum_generation"], "tumors.maximum_generation", 1
        ),
        minimum_vessel_radius_mm=_nonnegative(
            section["minimum_vessel_radius_mm"], "tumors.minimum_vessel_radius_mm"
        ),
        candidate_spacing_mm=_positive(
            section["candidate_spacing_mm"], "tumors.candidate_spacing_mm"
        ),
        minimum_anchor_distance_mm=_nonnegative(
            section["minimum_anchor_distance_mm"], "tumors.minimum_anchor_distance_mm"
        ),
        maximum_placement_attempts=_integer(
            section["maximum_placement_attempts"],
            "tumors.maximum_placement_attempts",
            1,
        ),
        boundary_margin_mm=_nonnegative(
            section["boundary_margin_mm"], "tumors.boundary_margin_mm"
        ),
        maximum_overlap_fraction=_real(
            section["maximum_overlap_fraction"], "tumors.maximum_overlap_fraction"
        ),
        wall_offset_vox=_nonnegative(
            section["wall_offset_vox"], "tumors.wall_offset_vox"
        ),
        radius_range_mm=_interval(
            section["radius_range_mm"], "tumors.radius_range_mm", positive=True
        ),
        center_offset_fraction=_nonnegative(
            section["center_offset_fraction"], "tumors.center_offset_fraction"
        ),
        attachment_radius_mm=_positive(
            section["attachment_radius_mm"], "tumors.attachment_radius_mm"
        ),
        lobules=_integer(section["lobules"], "tumors.lobules", 0),
        lobule_scale_range=_interval(
            section["lobule_scale_range"], "tumors.lobule_scale_range", positive=True
        ),
        axis_scale_range=_interval(
            section["axis_scale_range"], "tumors.axis_scale_range", positive=True
        ),
        jitter_fraction=_nonnegative(
            section["jitter_fraction"], "tumors.jitter_fraction"
        ),
        main_axis_scales=_axis_scales(
            section["main_axis_scales"], "tumors.main_axis_scales"
        ),
        minimum_voxels=_integer(section["minimum_voxels"], "tumors.minimum_voxels", 1),
        minimum_contact_voxels=_integer(
            section["minimum_contact_voxels"], "tumors.minimum_contact_voxels", 0
        ),
    )
    if p.minimum_generation > p.maximum_generation:
        raise ValueError("minimum_generation must not exceed maximum_generation.")
    if not 0.0 <= p.maximum_overlap_fraction <= 1.0:
        raise ValueError("tumors.maximum_overlap_fraction must lie in [0, 1].")
    return p

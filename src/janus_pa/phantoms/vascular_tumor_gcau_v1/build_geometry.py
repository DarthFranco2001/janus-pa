"""Build the complete geometry of the ``vascular_tumor_gcau_v1`` phantom.

All configurable values come from ``parameters.toml``. Vessels are generated
first; ``tumor.generate_perivascular_tumors`` then calls ``deposition`` within
each tumor attempt and commits only valid pairs. This module preserves that
coupling, the generators' seeds, and their random draw order.

Arrays and coordinate columns follow (x, y, z). Coordinates are zero-based;
physical positions equal voxel coordinates times the isotropic voxel size,
without a half-voxel offset. No material or optical properties are assigned.
"""

from __future__ import annotations

import tomllib
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

from .geometry import deposition, tumor, vessel
from .geometry.tumor import TumorGeometry, TumorZone
from .geometry.vessel import VascularGeometry, VesselSegment

__all__ = ["PhantomGeometry", "build_geometry"]


@dataclass(slots=True, eq=False)
class PhantomGeometry:
    """Validated union masks, geometric metadata, and a parameter snapshot.

    ``tumor_mask`` includes deposit voxels and excludes vessels. ``zones``
    contains one ``TumorZone`` per accepted tumor/deposit pair, retaining both
    sets of metadata in their placement order. Counts refer to placements,
    not connected components. Individual tumors and deposits may overlap as
    allowed by the parameters; their union masks count each voxel once.

    ``vessel_segments`` retains vascular tree order and parent indices.
    ``root_positions_vox`` contains the continuous root coordinates.
    ``vessel_contact_mask`` marks deposit voxels in the outer 3x3x3 vascular
    neighborhood, as returned by the coupled generator.

    Arrays and metadata are retained from the generated results without extra
    full-volume copies. They remain writable; invariants are checked at build
    time only. ``parameters`` is a deep copy of the four loaded TOML tables.
    """

    vessel_mask: NDArray[np.bool_]
    tumor_mask: NDArray[np.bool_]
    deposition_mask: NDArray[np.bool_]
    vessel_contact_mask: NDArray[np.bool_]
    vessel_segments: tuple[VesselSegment, ...]
    root_positions_vox: NDArray[np.float64]
    zones: tuple[TumorZone, ...]
    voxel_size_mm: float
    placement_attempts: int
    parameters: dict[str, dict[str, object]]

    @property
    def placed_tumors(self) -> int:
        """Number of accepted tumor/deposit pairs."""
        return len(self.zones)


def build_geometry(parameters_path: str | Path | None = None) -> PhantomGeometry:
    """Load the TOML configuration and build validated phantom geometry.

    Parameters
    ----------
    parameters_path
        Path to a complete geometry TOML file. ``None`` uses
        ``parameters.toml`` beside this module, independently of the working
        directory. An explicit relative path is relative to the working
        directory. No experimental parameter defaults are supplied here.

    Returns
    -------
    PhantomGeometry
        The vascular, tumor, and deposit masks on one grid, with segment and
        accepted-pair metadata and the configuration used to generate them.

    Raises
    ------
    OSError
        The configuration file cannot be read.
    tomllib.TOMLDecodeError
        The file is not valid TOML.
    TypeError, ValueError
        A table or parameter is missing, unknown, or invalid. Parameter
        validation uses the existing generators' parsers without changing
        their schema or rules.
    RuntimeError
        Placement fails, or the generated geometry violates an invariant.
        No partial geometry is returned.

    Notes
    -----
    Deposit generation is invoked by the coupled tumor generator, not as a
    separate pass. A failed deposit rejects its tumor in the same attempt.
    The underlying placement API's behavior, including its requirement for
    eligible vascular anchors even when zero tumors are requested, is kept.
    Reproducibility has the same scope as the existing generators: the same
    code and numerical environment, not identical MATLAB samples.
    """
    path = (
        Path(__file__).with_name("parameters.toml")
        if parameters_path is None
        else Path(parameters_path)
    )
    with path.open("rb") as stream:
        parameters = tomllib.load(stream)

    # Optical assumptions share the file but do not participate in geometry.
    # Retain the four-table geometry snapshot and reject other unknown tables.
    parameters.pop("optical_properties", None)
    vessel._check_keys(parameters, {"grid", "vessels", "tumors", "deposits"}, "root")
    # Reuse the current schema and reject invalid tables before allocating masks.
    vessel._parse_parameters(parameters["grid"], parameters["vessels"])
    tumor._parse_parameters(parameters["tumors"])
    deposition._parse_parameters(parameters["deposits"])

    vascular = vessel.generate_vascular_network(
        parameters["grid"], parameters["vessels"]
    )
    paired = tumor.generate_perivascular_tumors(
        vascular, parameters["tumors"], parameters["deposits"]
    )
    _validate_geometry(vascular, paired, parameters)

    return PhantomGeometry(
        vessel_mask=vascular.vessel_mask,
        tumor_mask=paired.tumor_mask,
        deposition_mask=paired.deposition_mask,
        vessel_contact_mask=paired.vessel_contact_mask,
        vessel_segments=vascular.segments,
        root_positions_vox=vascular.root_positions_vox,
        zones=paired.zones,
        voxel_size_mm=vascular.voxel_size_mm,
        placement_attempts=paired.placement_attempts,
        parameters=deepcopy(parameters),
    )


def _validate_geometry(
    vascular: VascularGeometry,
    paired: TumorGeometry,
    parameters: dict[str, dict[str, object]],
) -> None:
    """Check assembled geometry without repairing or modifying any output."""
    shape = tuple(parameters["grid"]["volume_size"])
    step = parameters["grid"]["voxel_size_mm"]
    masks = {
        "vessel_mask": vascular.vessel_mask,
        "tumor_mask": paired.tumor_mask,
        "deposition_mask": paired.deposition_mask,
        "vessel_contact_mask": paired.vessel_contact_mask,
    }
    for name, mask in masks.items():
        if (
            not isinstance(mask, np.ndarray)
            or mask.dtype != np.bool_
            or mask.shape != shape
        ):
            raise RuntimeError(f"{name} must be a boolean array with shape {shape}.")
    if vascular.voxel_size_mm != step or paired.voxel_size_mm != step:
        raise RuntimeError("Generated voxel sizes do not match the configured grid.")
    if np.any(vascular.vessel_mask & paired.tumor_mask):
        raise RuntimeError("The vessel and tumor masks overlap.")
    if np.any(paired.deposition_mask & ~paired.tumor_mask):
        raise RuntimeError("The deposition mask is not contained in the tumor mask.")
    if np.any(paired.vessel_contact_mask & ~paired.deposition_mask):
        raise RuntimeError("The vessel contact mask contains non-deposit voxels.")

    requested = parameters["tumors"]["number_of_tumors"]
    if paired.placed_tumors != requested:
        raise RuntimeError(
            f"Placed {paired.placed_tumors} tumor/deposit pairs; requested {requested}."
        )
    attempt_limit = parameters["tumors"]["maximum_placement_attempts"]
    if not requested <= paired.placement_attempts <= attempt_limit:
        raise RuntimeError("The placement attempt count is inconsistent.")

    for index, zone in enumerate(paired.zones):
        if not 0 <= zone.segment_index < len(vascular.segments):
            raise RuntimeError(f"Zone {index} references an invalid vessel segment.")
        segment = vascular.segments[zone.segment_index]
        if (
            zone.voxel_size_mm != step
            or zone.generation != segment.generation
            or zone.vessel_radius_mm != segment.radius_mm
        ):
            raise RuntimeError(f"Zone {index} has inconsistent vascular metadata.")

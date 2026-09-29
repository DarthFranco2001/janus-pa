"""Interactive visualization of the vascular-tumor-GCAu phantom geometry."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import plotly.graph_objects as go


def _isosurface_trace(
    mask: np.ndarray,
    *,
    voxel_size_mm: float,
    name: str,
    color: str,
    opacity: float,
) -> go.Isosurface:
    """Create an interactive isosurface from a 3D binary mask."""
    mask = np.asarray(mask, dtype=bool)

    if mask.ndim != 3:
        raise ValueError("mask must be a three-dimensional array.")

    if not np.any(mask):
        raise ValueError(f"{name} mask is empty.")

    nx, ny, nz = mask.shape

    x = np.arange(nx, dtype=float) * voxel_size_mm
    y = np.arange(ny, dtype=float) * voxel_size_mm
    z = np.arange(nz, dtype=float) * voxel_size_mm

    x_grid, y_grid, z_grid = np.meshgrid(
        x,
        y,
        z,
        indexing="ij",
    )

    return go.Isosurface(
        x=x_grid.ravel(),
        y=y_grid.ravel(),
        z=z_grid.ravel(),
        value=mask.astype(np.uint8).ravel(),
        isomin=0.5,
        isomax=0.5,
        surface_count=1,
        colorscale=[
            [0.0, color],
            [1.0, color],
        ],
        showscale=False,
        opacity=opacity,
        name=name,
        showlegend=True,
        caps=dict(
            x_show=False,
            y_show=False,
            z_show=False,
        ),
    )


def create_geometry_figure(
    vessel_mask: np.ndarray,
    tumor_mask: np.ndarray,
    deposition_mask: np.ndarray,
    *,
    voxel_size_mm: float,
) -> go.Figure:
    """Create an interactive 3D representation of the phantom geometry."""
    vessel_mask = np.asarray(vessel_mask, dtype=bool)
    tumor_mask = np.asarray(tumor_mask, dtype=bool)
    deposition_mask = np.asarray(deposition_mask, dtype=bool)

    if not (
        vessel_mask.shape
        == tumor_mask.shape
        == deposition_mask.shape
    ):
        raise ValueError(
            "All geometry masks must have the same shape."
        )

    figure = go.Figure()

    if np.any(vessel_mask):
        figure.add_trace(
            _isosurface_trace(
                vessel_mask,
                voxel_size_mm=voxel_size_mm,
                name="Blood vessels",
                color="darkred",
                opacity=0.35,
            )
        )

    if np.any(tumor_mask):
        figure.add_trace(
            _isosurface_trace(
                tumor_mask,
                voxel_size_mm=voxel_size_mm,
                name="Tumors",
                color="lightcoral",
                opacity=0.50,
            )
        )

    if np.any(deposition_mask):
        figure.add_trace(
            _isosurface_trace(
                deposition_mask,
                voxel_size_mm=voxel_size_mm,
                name="GC-AuNP deposition",
                color="gold",
                opacity=0.95,
            )
        )

    figure.update_layout(
        scene=dict(
            xaxis_title="x [mm]",
            yaxis_title="y [mm]",
            zaxis_title="z [mm]",
            aspectmode="data",
        ),
        legend=dict(
            title="Geometry",
        ),
        margin=dict(
            l=0,
            r=0,
            b=0,
            t=0,
        ),
    )

    return figure


def save_interactive_figure(
    figure: go.Figure,
    output_path: str | Path,
) -> None:
    """Save the interactive figure as a standalone HTML file."""
    output_path = Path(output_path)
    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    figure.write_html(
        output_path,
        include_plotlyjs=True,
        full_html=True,
    )
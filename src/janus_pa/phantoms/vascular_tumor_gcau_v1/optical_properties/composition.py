"""Effective optical composition of vascular_tumor_gcau_v1.

Curated inputs already use nm, m^-1, m^2/mol and dimensionless fractions.
No SI conversions, spectral fits or wavelength selection are performed here.
Wang 2010 Patient 1 background/tumor fractions are set in parameters.toml
and used directly without renormalization; adipose labels the background.
"""

from __future__ import annotations

import csv
import json
import tomllib
from collections.abc import Mapping
from dataclasses import dataclass, fields
from numbers import Real
from pathlib import Path
from types import MappingProxyType

import numpy as np
from numpy.typing import ArrayLike, NDArray

from janus_pa.kernel.optics import (
    combine_absorption,
    molar_absorption,
    reduced_to_scattering,
)
from janus_pa.kernel.spectra import (
    ExtrapolationPolicy,
    PchipSpectrum,
    power_law_spectrum,
)


def _physical(values: ArrayLike, name: str, *, anisotropy: bool = False) -> None:
    array = np.asarray(values, dtype=float)
    if not np.all(np.isfinite(array)) or np.any(array < 0):
        raise ValueError(f"{name} must be finite and nonnegative.")
    if anisotropy and np.any(array >= 1):
        raise ValueError(f"{name} must satisfy 0 <= g < 1.")


def _validate_eta(eta: float) -> float:
    """Validate an experimental effective contrast-agent loading factor."""
    if isinstance(eta, (bool, np.bool_)) or not isinstance(eta, Real):
        raise TypeError("eta must be a real numeric scalar; booleans are invalid.")
    if not 0 <= eta <= 1 or not np.isfinite(float(eta)):
        raise ValueError("eta must be finite and satisfy 0 <= eta <= 1.")
    return float(eta)


def _readonly(values: ArrayLike) -> NDArray[np.float64]:
    array = np.array(values, dtype=float, copy=True)
    array.setflags(write=False)
    return array


@dataclass(frozen=True, slots=True)
class OpticalParameters:
    """Phantom assumptions; source spectra and Ghosh values are not defaults."""

    oxygen_saturation: float
    total_hemoglobin_mol_m3: float
    adipose_water_fraction: float
    adipose_fat_fraction: float
    carcinoma_water_fraction: float
    carcinoma_fat_fraction: float
    blood_water_fraction: float
    gc_anchor_wavelength_nm: float
    extrapolation: ExtrapolationPolicy = "error"

    def __post_init__(self) -> None:
        for field in fields(self):
            if field.name == "extrapolation":
                continue
            value = getattr(self, field.name)
            if isinstance(value, (bool, np.bool_)) or np.ndim(value) != 0:
                raise ValueError(f"{field.name} must be a numeric scalar.")
            _physical(value, field.name)
            if (
                field.name.endswith("fraction") or field.name == "oxygen_saturation"
            ) and value > 1:
                raise ValueError(f"{field.name} must be <= 1.")
        if self.gc_anchor_wavelength_nm <= 0:
            raise ValueError("gc_anchor_wavelength_nm must be positive.")
        if self.extrapolation not in ("error", "pchip"):
            raise ValueError("extrapolation must be 'error' or 'pchip'.")


def load_optical_parameters(path: str | Path | None = None) -> OpticalParameters:
    """Read [optical_properties]; only the extrapolation policy is optional."""
    path = (
        Path(path)
        if path is not None
        else Path(__file__).parents[1] / "parameters.toml"
    )
    with path.open("rb") as stream:
        table = tomllib.load(stream)["optical_properties"]
    return OpticalParameters(**table)


@dataclass(frozen=True, slots=True)
class BreastScatteringFit:
    """Jacques Eq. 1 fit, already SI, for a selected Peters breast entry.

    The recovered samples cover 540, 700 and 900 nm. Their support is provenance,
    not a validity guarantee or a restriction on analytic model evaluation.
    """

    a_m_inv: float
    b: float
    reference_wavelength_nm: float = 500.0

    def __post_init__(self) -> None:
        for name in ("a_m_inv", "b", "reference_wavelength_nm"):
            value = getattr(self, name)
            if np.ndim(value) != 0 or isinstance(value, (bool, np.bool_)):
                raise ValueError(f"{name} must be a numeric scalar.")
            _physical(value, name)
        if self.reference_wavelength_nm <= 0:
            raise ValueError("reference_wavelength_nm must be positive.")

    @property
    def source_sample_support_nm(self) -> tuple[float, float]:
        """Recovered Peters subset support, never an analytic validity range."""
        return (540.0, 900.0)

    def evaluate(self, wavelengths_nm: ArrayLike) -> NDArray[np.float64]:
        """Predict reduced scattering, including outside recovered support."""
        return power_law_spectrum(
            wavelengths_nm, self.a_m_inv, self.b, self.reference_wavelength_nm
        )


@dataclass(frozen=True, slots=True, eq=False)
class OpticalData:
    """Curated spectra received directly or loaded from the local catalog.

    The phantom maps curated Ghosh normal breast to background/adipose and
    malignant breast to carcinoma. Both scalar values are held constant as
    wavelength-independent phantom assumptions, not measurements at 810/944 nm.
    Their provenance is separate from Peters/Jacques reduced scattering;
    total scattering is mu_s_prime/(1-g). Xu/PPRM is not used.
    Blood-g duplicate wavelengths must already have been averaged before
    constructing its PchipSpectrum; load_optical_data performs that step.
    """

    hb: PchipSpectrum
    hbo2: PchipSpectrum
    water: PchipSpectrum
    fat: PchipSpectrum
    adipose_reduced_scattering: BreastScatteringFit
    carcinoma_reduced_scattering: BreastScatteringFit
    blood_scattering: PchipSpectrum
    blood_anisotropy: PchipSpectrum
    gc_normalized_pa: PchipSpectrum
    adipose_g: float
    carcinoma_g: float

    def __post_init__(self) -> None:
        for field in fields(self):
            value = getattr(self, field.name)
            if field.name in (
                "adipose_reduced_scattering",
                "carcinoma_reduced_scattering",
            ):
                if not isinstance(value, BreastScatteringFit):
                    raise TypeError(f"{field.name} must be a BreastScatteringFit.")
            elif field.name not in ("adipose_g", "carcinoma_g"):
                if not isinstance(value, PchipSpectrum):
                    raise TypeError(f"{field.name} must be a PchipSpectrum.")
                _physical(
                    value.values,
                    field.name,
                    anisotropy=field.name == "blood_anisotropy",
                )
            else:
                if isinstance(value, PchipSpectrum) or np.ndim(value) != 0:
                    raise ValueError(f"{field.name} must be a scalar.")
                _physical(value, field.name, anisotropy=True)

    @property
    def source_support_nm(self) -> Mapping[str, tuple[float, float]]:
        """Sample supports, not analytic-fit validity or prediction intervals."""
        return MappingProxyType(
            {
                field.name: (
                    value.source_sample_support_nm
                    if isinstance(value, BreastScatteringFit)
                    else value.support_nm
                )
                for field in fields(self)
                if isinstance(
                    value := getattr(self, field.name),
                    (PchipSpectrum, BreastScatteringFit),
                )
            }
        )


def _data_root(path: str | Path | None) -> Path:
    if path is not None:
        return Path(path).resolve()
    # Locate a source checkout independently of cwd. Installed packages must
    # receive data_root explicitly; private data are never bundled in a wheel.
    for parent in Path(__file__).resolve().parents:
        if (parent / "pyproject.toml").is_file() and (parent / "data").is_dir():
            return parent / "data"
    raise FileNotFoundError("Cannot locate repository data; pass data_root explicitly.")


def load_optical_data(data_root: str | Path | None = None) -> OpticalData:
    """Read selected optical CSVs registered in curated/catalog.json.

    data_root denotes the repository's data directory, not its curated layer.
    Catalog column units are checked; no numeric data are copied or converted.
    Missing private files fail explicitly. Checksums/provenance auditing remain
    the responsibility of scripts/data_catalog.py.
    """
    domain = _data_root(data_root) / "optical_properties"
    with (domain / "curated/catalog.json").open(encoding="utf-8") as stream:
        catalog = json.load(stream)
    tables = {table["path"]: table for table in catalog["tables"]}

    def read_table(relative: str, expected_units: Mapping[str, str]) -> list[dict]:
        if relative not in tables:
            raise ValueError(
                f"Required table is absent from curated catalog: {relative}"
            )
        units = {entry["name"]: entry["unit"] for entry in tables[relative]["columns"]}
        if any(units.get(column) != unit for column, unit in expected_units.items()):
            raise ValueError(
                f"Noncanonical units in {relative}; expected {expected_units}."
            )
        with (domain / relative).open(newline="", encoding="utf-8") as stream:
            return list(csv.DictReader(stream))

    def read(
        source: str, filename: str, column: str, unit: str
    ) -> tuple[np.ndarray, np.ndarray]:
        relative = f"curated/{source}/{filename}.csv"
        rows = read_table(relative, {"wavelength_nm": "nm", column: unit})
        x = np.array([float(row["wavelength_nm"]) for row in rows])
        y = np.array([float(row[column]) for row in rows])
        if not len(x) or not np.all(np.isfinite(x)) or np.any(x <= 0):
            raise ValueError(f"Invalid wavelengths in {relative}.")
        _physical(y, relative, anisotropy=column == "anisotropy")
        order = np.argsort(x, kind="stable")
        return x[order], y[order]

    def spectrum(
        source: str,
        filename: str,
        column: str,
        unit: str,
        *,
        average_duplicates: bool = False,
    ) -> PchipSpectrum:
        x, y = read(source, filename, column, unit)
        if average_duplicates:
            x, inverse, counts = np.unique(x, return_inverse=True, return_counts=True)
            y = np.bincount(inverse, weights=y) / counts
        return PchipSpectrum(x, y)

    def g_value(filename: str) -> float:
        _, y = read("ghosh_2001_breast_anisotropy", filename, "anisotropy", "1")
        if len(y) != 1:
            raise ValueError("Expected one measured Ghosh anisotropy value.")
        return float(y[0])

    def breast_fit(row_index: int, tissue_label: str) -> BreastScatteringFit:
        relative = (
            "curated/jacques_2013_tissue_review/table1_published_scattering_fits.csv"
        )
        rows = read_table(
            relative,
            {
                "source_row_index": "1",
                "source_tissue_label": "text",
                "source_reference_label": "text",
                "reference_wavelength_nm": "nm",
                "eq1_a_m_inv": "m^-1",
                "eq1_b": "1",
            },
        )
        selected = [row for row in rows if row["source_row_index"] == str(row_index)]
        if len(selected) != 1:
            raise ValueError(f"Expected one Jacques Table 1 row {row_index}.")
        row = selected[0]
        if (
            row["source_tissue_label"] != tissue_label
            or row["source_reference_label"] != "Peters et al 1990"
        ):
            raise ValueError(
                f"Unexpected Peters provenance for Jacques row {row_index}."
            )
        if float(row["reference_wavelength_nm"]) != 500.0:
            raise ValueError("Jacques Eq. 1 requires a 500 nm reference wavelength.")
        return BreastScatteringFit(
            a_m_inv=float(row["eq1_a_m_inv"]),
            b=float(row["eq1_b"]),
            reference_wavelength_nm=float(row["reference_wavelength_nm"]),
        )

    return OpticalData(
        hb=spectrum(
            "prahl_1998_hemoglobin",
            "hb_molar_absorption",
            "molar_absorption_m2_per_mol",
            "m^2/mol",
        ),
        hbo2=spectrum(
            "prahl_1998_hemoglobin",
            "hbo2_molar_absorption",
            "molar_absorption_m2_per_mol",
            "m^2/mol",
        ),
        water=spectrum(
            "hale_querry_1973_water",
            "water_absorption",
            "absorption_coefficient_m_inv",
            "m^-1",
        ),
        fat=spectrum(
            "van_veen_2004_fat",
            "fat_absorption",
            "absorption_coefficient_m_inv",
            "m^-1",
        ),
        adipose_reduced_scattering=breast_fit(52, "adipose breast"),
        carcinoma_reduced_scattering=breast_fit(50, "carcinoma breast"),
        blood_scattering=spectrum(
            "friebel_2006_blood",
            "blood_scattering",
            "scattering_coefficient_m_inv",
            "m^-1",
        ),
        blood_anisotropy=spectrum(
            "friebel_2006_blood",
            "blood_anisotropy",
            "anisotropy",
            "1",
            average_duplicates=True,
        ),
        gc_normalized_pa=spectrum(
            "dumani_2017_gcau", "pa_normalized", "normalized_photoacoustic_signal", "1"
        ),
        adipose_g=g_value("normal_breast_anisotropy"),
        carcinoma_g=g_value("malignant_breast_anisotropy"),
    )


@dataclass(frozen=True, slots=True, eq=False)
class MaterialProperties:
    """Finite optical coefficients (m^-1) and g, copied into read-only arrays."""

    mu_a: NDArray[np.float64]
    mu_s: NDArray[np.float64]
    g: NDArray[np.float64]

    def __post_init__(self) -> None:
        arrays = np.broadcast_arrays(self.mu_a, self.mu_s, self.g)
        for name, value in zip(("mu_a", "mu_s", "g"), arrays, strict=True):
            _physical(value, name, anisotropy=name == "g")
            object.__setattr__(self, name, _readonly(value))


@dataclass(frozen=True, slots=True, eq=False)
class PhantomOpticalProperties:
    """Three base materials plus an additive intratumoral GC absorption term.

    Every property has the query shape: scalar () or one-dimensional (N,).
    Deposition is a view of the effective composition, not a fourth base tissue.
    eta records the experimental effective contrast-agent loading factor.
    """

    wavelengths_nm: NDArray[np.float64]
    adipose: MaterialProperties
    carcinoma: MaterialProperties
    blood: MaterialProperties
    gc_mu_a: NDArray[np.float64]
    parameters: OpticalParameters
    source_support_nm: Mapping[str, tuple[float, float]]
    eta: float

    def __post_init__(self) -> None:
        object.__setattr__(self, "eta", _validate_eta(self.eta))
        wave = _readonly(self.wavelengths_nm)
        if (
            wave.ndim > 1
            or wave.size == 0
            or not np.all(np.isfinite(wave))
            or np.any(wave <= 0)
        ):
            raise ValueError(
                "Supply a positive finite wavelength scalar or nonempty 1-D array."
            )
        _physical(self.gc_mu_a, "gc_mu_a")
        for material in (self.adipose, self.carcinoma, self.blood):
            if material.mu_a.shape != wave.shape:
                raise ValueError(
                    "Material properties must match the requested wavelength shape."
                )
        if np.shape(self.gc_mu_a) != wave.shape:
            raise ValueError("GC absorption must match the requested wavelength shape.")
        object.__setattr__(self, "wavelengths_nm", wave)
        object.__setattr__(self, "gc_mu_a", _readonly(self.gc_mu_a))
        object.__setattr__(
            self, "source_support_nm", MappingProxyType(dict(self.source_support_nm))
        )

    @property
    def deposition(self) -> MaterialProperties:
        """Carcinoma plus effective GC absorption, with identical mu_s and g."""
        return MaterialProperties(
            combine_absorption(self.carcinoma.mu_a, self.gc_mu_a),
            self.carcinoma.mu_s,
            self.carcinoma.g,
        )


def compose_optical_properties(
    wavelengths_nm: ArrayLike,
    data: OpticalData,
    parameters: OpticalParameters,
    *,
    eta: float,
) -> PhantomOpticalProperties:
    """Evaluate the phantom at supplied wavelengths, without I/O.

    eta is a required effective contrast-agent loading factor in [0, 1].
    Pass eta=0 explicitly for the control; the returned properties retain eta.
    GC effective kappa = kappa_Hb(anchor) * PA(lambda)/PA(anchor), and
    c_GC_eff = eta*c_total_Hb. This is an effective phantom model, not measured
    absolute nanoparticle extinction or a calibrated nanoparticle concentration.
    The unresolved Dumani provenance/calibration is not reinterpreted.
    """
    eta = _validate_eta(eta)
    wave = np.asarray(wavelengths_nm, dtype=float)
    if (
        wave.ndim > 1
        or wave.size == 0
        or not np.all(np.isfinite(wave))
        or np.any(wave <= 0)
    ):
        raise ValueError(
            "Supply a positive finite wavelength scalar or nonempty 1-D array."
        )

    def evaluate(
        spectrum: PchipSpectrum, query: ArrayLike = wave
    ) -> NDArray[np.float64]:
        value = spectrum.evaluate(query, extrapolation=parameters.extrapolation)
        _physical(value, "evaluated spectrum")
        return value

    def tissue(
        mu_a: ArrayLike, reduced: BreastScatteringFit, g: float
    ) -> MaterialProperties:
        return MaterialProperties(
            mu_a,
            reduced_to_scattering(reduced.evaluate(wave), g),
            np.full(wave.shape, g),
        )

    water, fat = evaluate(data.water), evaluate(data.fat)
    adipose = tissue(
        combine_absorption(
            parameters.adipose_water_fraction * water,
            parameters.adipose_fat_fraction * fat,
        ),
        data.adipose_reduced_scattering,
        data.adipose_g,
    )
    carcinoma = tissue(
        combine_absorption(
            parameters.carcinoma_water_fraction * water,
            parameters.carcinoma_fat_fraction * fat,
        ),
        data.carcinoma_reduced_scattering,
        data.carcinoma_g,
    )
    # Nominal venous whole-blood absorption; total Hb is already per volume of
    # whole blood, so no additional hematocrit factor applies. Friebel mu_s/g
    # have separate provenance and do not imply an identical physical sample.
    total_hb = parameters.total_hemoglobin_mol_m3
    blood = MaterialProperties(
        combine_absorption(
            molar_absorption(
                evaluate(data.hb), (1 - parameters.oxygen_saturation) * total_hb
            ),
            molar_absorption(
                evaluate(data.hbo2), parameters.oxygen_saturation * total_hb
            ),
            parameters.blood_water_fraction * water,
        ),
        evaluate(data.blood_scattering),  # Friebel supplies total mu_s directly.
        evaluate(data.blood_anisotropy),
    )
    anchor = parameters.gc_anchor_wavelength_nm
    pa_anchor = evaluate(data.gc_normalized_pa, anchor)
    if pa_anchor <= 0:
        raise ValueError("GC normalized PA must be positive at the anchor wavelength.")
    gc_kappa = evaluate(data.hb, anchor) * evaluate(data.gc_normalized_pa) / pa_anchor
    gc_mu_a = molar_absorption(gc_kappa, eta * total_hb)
    return PhantomOpticalProperties(
        wave,
        adipose,
        carcinoma,
        blood,
        gc_mu_a,
        parameters,
        data.source_support_nm,
        eta=eta,
    )

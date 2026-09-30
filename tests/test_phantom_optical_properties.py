"""Self-contained fixtures: private numerical tables are not required."""

import csv
import json
import tomllib
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from janus_pa.kernel.spectra import PchipSpectrum
from janus_pa.phantoms.vascular_tumor_gcau_v1.optical_properties import (
    BreastScatteringFit,
    MaterialProperties,
    OpticalData,
    build_optical_maps,
    compose_optical_properties,
    load_optical_data,
    load_optical_parameters,
)


@pytest.fixture
def parameters():
    return load_optical_parameters()


@pytest.fixture
def data():
    def spectrum(values):
        return PchipSpectrum([600, 680, 900], values)

    return OpticalData(
        hb=spectrum([10, 20, 30]),
        hbo2=spectrum([30, 40, 50]),
        water=spectrum([2, 4, 6]),
        fat=spectrum([6, 8, 10]),
        adipose_reduced_scattering=BreastScatteringFit(1000.125, 0.5),
        carcinoma_reduced_scattering=BreastScatteringFit(2000.375, 1.5),
        blood_scattering=spectrum([1000, 1200, 1400]),
        blood_anisotropy=spectrum([0.7, 0.75, 0.8]),
        gc_normalized_pa=spectrum([0.5, 1, 0.25]),
        adipose_g=0.8,
        carcinoma_g=0.9,
    )


@pytest.fixture
def geometry():
    # Same public mask interface as PhantomGeometry, deliberately small.
    vessel = np.zeros((2, 2, 2), dtype=bool)
    tumor, deposition = vessel.copy(), vessel.copy()
    vessel[0, 0, 0] = True
    tumor[1, :, :] = True
    deposition[1, 1, 1] = True
    return SimpleNamespace(
        vessel_mask=vessel, tumor_mask=tumor, deposition_mask=deposition
    )


def test_nominal_whole_blood_parameters_are_preserved():
    parameters = load_optical_parameters()
    assert parameters.blood_water_fraction == 0.80
    assert parameters.oxygen_saturation == 0.75
    assert parameters.total_hemoglobin_mol_m3 == 2.3255813953488373
    assert parameters.total_hemoglobin_mol_m3 == 150 / 64.5


def test_composition_known_wavelength_independent_expected(data, parameters):
    result = compose_optical_properties(680, data, parameters, eta=0.3)
    # Known synthetic samples; expected values use equations, not kernel calls.
    total_hb = 150 / 64.5
    assert_allclose(result.adipose.mu_a, 0.218 * 4 + 0.806 * 8)
    assert_allclose(result.carcinoma.mu_a, 0.313 * 4 + 0.663 * 8)
    assert_allclose(result.blood.mu_a, total_hb * (0.25 * 20 + 0.75 * 40) + 0.8 * 4)
    assert_allclose(result.adipose.mu_s, 1000.125 * (680 / 500) ** -0.5 / 0.2)
    assert_allclose(result.carcinoma.mu_s, 2000.375 * (680 / 500) ** -1.5 / 0.1)
    assert_allclose(result.blood.mu_s, 1200)  # No reduced-to-total conversion.
    assert_allclose(result.blood.g, 0.75)
    assert_allclose(result.gc_mu_a, 0.3 * total_hb * 20)
    assert_allclose(result.deposition.mu_a, result.carcinoma.mu_a + 0.3 * total_hb * 20)
    assert_array_equal(result.deposition.mu_s, result.carcinoma.mu_s)
    assert_array_equal(result.deposition.g, result.carcinoma.g)
    assert result.wavelengths_nm.shape == ()
    assert not result.blood.mu_a.flags.writeable


def test_eta_changes_only_deposited_absorption(data, parameters):
    control = compose_optical_properties([680, 900], data, parameters, eta=0.0)
    active = compose_optical_properties([680, 900], data, parameters, eta=0.3)
    for name in ("adipose", "carcinoma", "blood"):
        for field in ("mu_a", "mu_s", "g"):
            assert_array_equal(
                getattr(getattr(control, name), field),
                getattr(getattr(active, name), field),
            )
    assert_array_equal(control.gc_mu_a, np.zeros(2))
    assert_array_equal(control.deposition.mu_a, control.carcinoma.mu_a)
    assert np.all(active.gc_mu_a > control.gc_mu_a)
    assert np.all(active.deposition.mu_a > control.deposition.mu_a)
    assert_array_equal(active.deposition.mu_s, control.deposition.mu_s)
    assert_array_equal(active.deposition.g, control.deposition.g)
    assert_allclose(active.gc_mu_a, 0.3 * (150 / 64.5) * np.array([20, 5]))


@pytest.mark.parametrize(
    "eta", [0, 0.3, 1, np.float32(0.3), np.float64(0.7), np.int64(1)]
)
def test_returned_properties_retain_eta(data, parameters, eta):
    result = compose_optical_properties(680, data, parameters, eta=eta)
    assert result.eta == eta
    assert result.parameters is parameters
    assert not hasattr(parameters, "eta")


def test_unit_eta_matches_hb_anchor(data, parameters):
    # Deliberately use PA(anchor) != 1 to verify the relative normalization.
    data = replace(data, gc_normalized_pa=PchipSpectrum([600, 680, 900], [1, 2, 0.5]))
    result = compose_optical_properties([680, 900], data, parameters, eta=1.0)
    assert parameters.gc_anchor_wavelength_nm == 680
    assert_allclose(result.gc_mu_a[0], parameters.total_hemoglobin_mol_m3 * 20)
    assert_allclose(
        result.gc_mu_a[1], parameters.total_hemoglobin_mol_m3 * 20 * 0.5 / 2
    )


def test_eta_is_required_and_keyword_only(data, parameters):
    with pytest.raises(TypeError, match="eta"):
        compose_optical_properties(680, data, parameters)
    with pytest.raises(TypeError):
        compose_optical_properties(680, data, parameters, 0.3)


@pytest.mark.parametrize("eta", [-0.1, 1.1, np.nan, np.inf, -np.inf])
def test_invalid_eta_range(data, parameters, eta):
    with pytest.raises(ValueError, match="eta"):
        compose_optical_properties(680, data, parameters, eta=eta)


@pytest.mark.parametrize(
    "eta",
    [
        True,
        False,
        np.bool_(True),
        np.bool_(False),
        "0.3",
        None,
        0.3 + 0j,
        [0.3],
        np.array([0.3]),
        np.array(0.3),
    ],
)
def test_invalid_eta_type(data, parameters, eta):
    with pytest.raises(TypeError, match="eta"):
        compose_optical_properties(680, data, parameters, eta=eta)


def test_policy_and_retained_support(data, parameters):
    with pytest.raises(ValueError, match="support"):
        compose_optical_properties(
            944, data, replace(parameters, extrapolation="error"), eta=0.3
        )
    # A constant synthetic PA shape avoids unphysical polynomial extrapolation.
    data = replace(data, gc_normalized_pa=PchipSpectrum([600, 680, 900], [1, 1, 1]))
    result = compose_optical_properties(
        944, data, replace(parameters, extrapolation="pchip"), eta=0.3
    )
    assert result.source_support_nm["adipose_reduced_scattering"] == (540, 900)
    assert result.parameters.extrapolation == "pchip"
    with pytest.raises(TypeError):
        result.source_support_nm["hb"] = (0, 1000)


def test_zero_gc_anchor_is_rejected(data, parameters):
    data = replace(data, gc_normalized_pa=PchipSpectrum([600, 680, 900], [1, 0, 1]))
    with pytest.raises(ValueError, match="anchor"):
        compose_optical_properties(680, data, parameters, eta=0.3)


def test_invalid_source_type_and_extrapolated_g(data, parameters):
    with pytest.raises(TypeError, match="PchipSpectrum"):
        replace(data, hb=0.5)
    data = replace(
        data,
        blood_anisotropy=PchipSpectrum([600, 680, 900], [0.1, 0.2, 0.99]),
        gc_normalized_pa=PchipSpectrum([600, 680, 900], [1, 1, 1]),
    )
    with pytest.raises(ValueError, match="0 <= g < 1"):
        compose_optical_properties(
            944, data, replace(parameters, extrapolation="pchip"), eta=0.3
        )


@pytest.mark.parametrize("query", [[], [[680]], np.nan, 0])
def test_invalid_composition_queries(data, parameters, query):
    with pytest.raises(ValueError):
        compose_optical_properties(query, data, parameters, eta=0.3)


def test_patient1_fractions_are_preserved_without_renormalization():
    parameters = load_optical_parameters()
    assert parameters.adipose_water_fraction == 0.218
    assert parameters.adipose_fat_fraction == 0.806
    assert parameters.carcinoma_water_fraction == 0.313
    assert parameters.carcinoma_fat_fraction == 0.663
    assert_allclose(
        parameters.adipose_water_fraction + parameters.adipose_fat_fraction, 1.024
    )
    assert_allclose(
        parameters.carcinoma_water_fraction + parameters.carcinoma_fat_fraction, 0.976
    )


@pytest.mark.parametrize("tissue", ["adipose", "carcinoma"])
@pytest.mark.parametrize("fraction", [0.0, 0.1, 1.0])
def test_tissue_fractions_are_independent(parameters, tissue, fraction):
    changed = replace(parameters, **{f"{tissue}_water_fraction": fraction})
    assert getattr(changed, f"{tissue}_water_fraction") == fraction
    assert getattr(changed, f"{tissue}_fat_fraction") == getattr(
        parameters, f"{tissue}_fat_fraction"
    )


@pytest.mark.parametrize(
    "field",
    [
        "adipose_water_fraction",
        "adipose_fat_fraction",
        "carcinoma_water_fraction",
        "carcinoma_fat_fraction",
        "blood_water_fraction",
    ],
)
@pytest.mark.parametrize("value", [-0.1, 1.1, np.nan, np.inf])
def test_fraction_bounds_are_validated_independently(parameters, field, value):
    with pytest.raises(ValueError, match=field):
        replace(parameters, **{field: value})


@pytest.mark.parametrize(
    "change",
    [
        {"oxygen_saturation": 1.1},
        {"total_hemoglobin_mol_m3": np.inf},
        {"blood_water_fraction": -0.1},
        {"gc_anchor_wavelength_nm": 0},
        {"extrapolation": "silent"},
    ],
)
def test_invalid_parameters(parameters, change):
    with pytest.raises(ValueError):
        replace(parameters, **change)


@pytest.mark.parametrize(
    "values", [(-1, 2, 0.5), (1, -2, 0.5), (1, 2, 1), (1, 2, np.nan)]
)
def test_invalid_material_properties(values):
    with pytest.raises(ValueError):
        MaterialProperties(*values)


def test_maps_shape_background_and_deposition(data, parameters, geometry):
    properties = compose_optical_properties(680, data, parameters, eta=0.3)
    original = geometry.deposition_mask.copy()
    maps = build_optical_maps(geometry, properties)
    for field in ("mu_a", "mu_s", "g"):
        array = getattr(maps, field)
        assert array.shape == (2, 2, 2)
        assert array.dtype == np.float64
        assert array[0, 0, 0] == getattr(properties.blood, field)
        assert array[0, 1, 1] == getattr(properties.adipose, field)
        assert array[1, 0, 0] == getattr(properties.carcinoma, field)
        assert array[1, 1, 1] == getattr(properties.deposition, field)
    assert_array_equal(geometry.deposition_mask, original)
    control = build_optical_maps(
        geometry, compose_optical_properties(680, data, parameters, eta=0.0)
    )
    assert_array_equal(maps.mu_s, control.mu_s)
    assert_array_equal(maps.g, control.g)
    assert_array_equal(maps.mu_a[~original], control.mu_a[~original])


def test_map_spectral_index(data, parameters, geometry):
    properties = compose_optical_properties([680, 900], data, parameters, eta=0.3)
    maps = build_optical_maps(geometry, properties, wavelength_index=1)
    assert maps.wavelength_nm == 900
    assert maps.mu_a[0, 0, 0] == properties.blood.mu_a[1]
    for index in (None, -1, 2, True, 0.5):
        with pytest.raises(ValueError):
            build_optical_maps(geometry, properties, wavelength_index=index)
    with pytest.raises(ValueError):
        build_optical_maps(
            geometry,
            compose_optical_properties(680, data, parameters, eta=0.3),
            wavelength_index=0,
        )


@pytest.mark.parametrize(
    "invalid", ["overlap", "outside", "shape", "dtype", "dimension"]
)
def test_map_invariants(data, parameters, geometry, invalid):
    if invalid == "overlap":
        geometry.tumor_mask[0, 0, 0] = True
    elif invalid == "outside":
        geometry.deposition_mask[0, 1, 1] = True
    elif invalid == "shape":
        geometry.tumor_mask = np.zeros((3, 2, 2), dtype=bool)
    elif invalid == "dtype":
        geometry.vessel_mask = geometry.vessel_mask.astype(int)
    else:
        geometry.vessel_mask = np.zeros((2, 2), dtype=bool)
    with pytest.raises(ValueError):
        build_optical_maps(
            geometry, compose_optical_properties(680, data, parameters, eta=0.3)
        )


@pytest.fixture
def catalog_root(tmp_path):
    """Synthetic spectra/fits and active Ghosh assumptions, in canonical units."""
    specs = [
        (
            "prahl_1998_hemoglobin",
            "hb_molar_absorption",
            "molar_absorption_m2_per_mol",
            "m^2/mol",
            [20, 30],
        ),
        (
            "prahl_1998_hemoglobin",
            "hbo2_molar_absorption",
            "molar_absorption_m2_per_mol",
            "m^2/mol",
            [40, 50],
        ),
        (
            "hale_querry_1973_water",
            "water_absorption",
            "absorption_coefficient_m_inv",
            "m^-1",
            [4, 6],
        ),
        (
            "van_veen_2004_fat",
            "fat_absorption",
            "absorption_coefficient_m_inv",
            "m^-1",
            [8, 10],
        ),
        (
            "friebel_2006_blood",
            "blood_scattering",
            "scattering_coefficient_m_inv",
            "m^-1",
            [1200, 1400],
        ),
        ("friebel_2006_blood", "blood_anisotropy", "anisotropy", "1", [0.6, 0.8, 0.9]),
        (
            "dumani_2017_gcau",
            "pa_normalized",
            "normalized_photoacoustic_signal",
            "1",
            [1, 0.25],
        ),
        (
            "ghosh_2001_breast_anisotropy",
            "normal_breast_anisotropy",
            "anisotropy",
            "1",
            [0.88],
        ),
        (
            "ghosh_2001_breast_anisotropy",
            "malignant_breast_anisotropy",
            "anisotropy",
            "1",
            [0.96],
        ),
    ]
    domain = tmp_path / "optical_properties"
    tables = []
    for source, name, column, unit, values in specs:
        relative = f"curated/{source}/{name}.csv"
        path = domain / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        waves = {1: [632], 2: [680, 1000], 3: [680, 680, 1000]}[len(values)]
        with path.open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["wavelength_nm", column])
            writer.writerows(zip(waves, values, strict=True))
        tables.append(
            {
                "path": relative,
                "columns": [
                    {"name": "wavelength_nm", "unit": "nm"},
                    {"name": column, "unit": unit},
                ],
            }
        )
    # Invented SI fits, including an unrelated entry; no breast sample CSVs.
    relative = "curated/jacques_2013_tissue_review/table1_published_scattering_fits.csv"
    path = domain / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    columns = {
        "source_row_index": "1",
        "source_tissue_label": "text",
        "source_reference_label": "text",
        "reference_wavelength_nm": "nm",
        "eq1_a_m_inv": "m^-1",
        "eq1_b": "1",
    }
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(columns)
        writer.writerows(
            [
                [1, "breast", "grouped mean", 500, 9000, 3],
                [50, "carcinoma breast", "Peters et al 1990", 500, 2000.375, 1.5],
                [52, "adipose breast", "Peters et al 1990", 500, 1000.125, 0.5],
            ]
        )
    tables.append(
        {
            "path": relative,
            "columns": [{"name": name, "unit": unit} for name, unit in columns.items()],
        }
    )
    (domain / "curated/catalog.json").write_text(json.dumps({"tables": tables}))
    return tmp_path


def test_catalog_loader_si_and_duplicate_mean(
    catalog_root, parameters, monkeypatch, tmp_path
):
    monkeypatch.chdir(tmp_path)
    data = load_optical_data(catalog_root)
    assert_array_equal(data.hb.values, [20, 30])
    assert_array_equal(data.blood_scattering.values, [1200, 1400])
    assert_allclose(data.blood_anisotropy.values, [0.7, 0.9])
    assert data.adipose_g == 0.88
    assert data.carcinoma_g == 0.96
    assert_allclose(
        compose_optical_properties(680, data, parameters, eta=0.3).blood.g, 0.7
    )


def test_catalog_missing_and_wrong_units(catalog_root):
    path = catalog_root / "optical_properties/curated/catalog.json"
    catalog = json.loads(path.read_text())
    catalog["tables"][0]["columns"][1]["unit"] = "cm^-1 M^-1"
    path.write_text(json.dumps(catalog))
    with pytest.raises(ValueError, match="Noncanonical"):
        load_optical_data(catalog_root)
    catalog["tables"].pop(0)
    path.write_text(json.dumps(catalog))
    with pytest.raises(ValueError, match="absent"):
        load_optical_data(catalog_root)


def test_geometry_accepts_optical_table_without_changing_geometry(
    monkeypatch, tmp_path
):
    import importlib

    module = importlib.import_module(
        "janus_pa.phantoms.vascular_tumor_gcau_v1.build_geometry"
    )
    config = Path(module.__file__).with_name("parameters.toml")
    original = config.read_text()
    calls = []

    class StopAfterParsing(Exception):
        pass

    def stop(grid, vessels):
        calls.append((grid, vessels))
        raise StopAfterParsing

    monkeypatch.setattr(module.vessel, "generate_vascular_network", stop)
    for text in (original, original.split("\n[optical_properties]\n")[0]):
        path = tmp_path / "parameters.toml"
        path.write_text(text)
        with pytest.raises(StopAfterParsing):
            module.build_geometry(path)
    assert calls[0] == calls[1]
    assert set(tomllib.loads(original)) == {
        "grid",
        "vessels",
        "tumors",
        "deposits",
        "optical_properties",
    }


def test_analytic_breast_fit_si_support_and_944(catalog_root, parameters):
    data = load_optical_data(catalog_root)
    assert parameters.extrapolation == "error"
    wave = np.array([680.0, 810.0, 944.0])
    result = compose_optical_properties(wave, data, parameters, eta=0.3)
    for name, amplitude, exponent, g in (
        ("adipose", 1000.125, 0.5, 0.88),
        ("carcinoma", 2000.375, 1.5, 0.96),
    ):
        fit = getattr(data, f"{name}_reduced_scattering")
        assert fit.a_m_inv == amplitude  # Already SI; no second factor of 100.
        assert fit.evaluate(500) == amplitude
        expected = amplitude * np.exp(-exponent * np.log(wave / 500))
        assert_allclose(fit.evaluate(wave), expected, rtol=1e-14)
        assert_allclose(getattr(result, name).mu_s, expected / (1 - g), rtol=1e-14)
        assert_array_equal(getattr(result, name).g, np.full(3, g))
        assert result.source_support_nm[f"{name}_reduced_scattering"] == (540, 900)
        assert wave[-1] > fit.source_sample_support_nm[1]
    # With two samples PCHIP is linear: independent Friebel/GC regression.
    fraction = (wave - 680) / (1000 - 680)
    assert_allclose(result.blood.mu_s, 1200 + 200 * fraction)
    assert_allclose(result.blood.g, 0.7 + 0.2 * fraction)
    assert_allclose(result.gc_mu_a, 0.3 * (150 / 64.5) * 20 * (1 - 0.75 * fraction))


@pytest.mark.parametrize(
    "source",
    [
        "hb",
        "hbo2",
        "water",
        "fat",
        "blood_scattering",
        "blood_anisotropy",
        "gc_normalized_pa",
    ],
)
def test_each_source_still_rejects_unsupported_queries(
    catalog_root, parameters, source
):
    data = load_optical_data(catalog_root)
    shortened = PchipSpectrum([680, 900], getattr(data, source).values)
    with pytest.raises(ValueError, match="support"):
        compose_optical_properties(
            944, replace(data, **{source: shortened}), parameters, eta=0.3
        )


@pytest.mark.parametrize("source", ["hb", "gc_normalized_pa"])
def test_anchor_requires_source_support(catalog_root, parameters, source):
    data = load_optical_data(catalog_root)
    shifted = PchipSpectrum([700, 1000], getattr(data, source).values)
    with pytest.raises(ValueError, match="support"):
        compose_optical_properties(
            810, replace(data, **{source: shifted}), parameters, eta=0.3
        )


@pytest.mark.parametrize(
    "column,unit",
    [("eq1_a_m_inv", "cm^-1"), ("eq1_b", "nm"), ("reference_wavelength_nm", "m")],
)
def test_fit_catalog_requires_canonical_units(catalog_root, column, unit):
    path = catalog_root / "optical_properties/curated/catalog.json"
    catalog = json.loads(path.read_text())
    table = catalog["tables"][-1]
    next(entry for entry in table["columns"] if entry["name"] == column)["unit"] = unit
    path.write_text(json.dumps(catalog))
    with pytest.raises(ValueError, match="Noncanonical"):
        load_optical_data(catalog_root)


@pytest.mark.parametrize(
    "change",
    [
        "missing",
        "duplicate",
        "label",
        "reference",
        "amplitude",
        "exponent",
        "wavelength",
    ],
)
def test_fit_catalog_rejects_wrong_entry_or_invalid_parameters(catalog_root, change):
    path = (
        catalog_root
        / "optical_properties/curated/jacques_2013_tissue_review/table1_published_scattering_fits.csv"
    )
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        fields = reader.fieldnames
        rows = list(reader)
    row = rows[-1]
    if change == "missing":
        rows.pop()
    elif change == "duplicate":
        rows.append(row.copy())
    else:
        column, value = {
            "label": ("source_tissue_label", "glandular breast"),
            "reference": ("source_reference_label", "another author"),
            "amplitude": ("eq1_a_m_inv", "nan"),
            "exponent": ("eq1_b", ""),
            "wavelength": ("reference_wavelength_nm", "600"),
        }[change]
        row[column] = value
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    with pytest.raises(ValueError):
        load_optical_data(catalog_root)


def test_breast_samples_cannot_replace_analytic_fit(data):
    with pytest.raises(TypeError, match="BreastScatteringFit"):
        replace(data, adipose_reduced_scattering=PchipSpectrum([540, 900], [100, 200]))

"""Synthetic integration tests plus an opt-in private-catalog regression."""

import os
from dataclasses import replace

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from janus_pa.kernel.spectra import PchipSpectrum, select_dual_wavelength_pair
from janus_pa.phantoms.vascular_tumor_gcau_v1.optical_properties import (
    BreastScatteringFit,
    OpticalData,
    load_optical_data,
    select_gcau_wavelength_pair,
    select_gcau_wavelength_pairs,
)
from janus_pa.phantoms.vascular_tumor_gcau_v1.optical_properties import (
    spectral_selection as selection,
)


@pytest.fixture
def data():
    def spectrum(values):
        return PchipSpectrum([680, 681, 682, 683], values)

    return OpticalData(
        hb=spectrum([2, 1, 4, 3]),
        hbo2=spectrum([2, 1.5, 3, 4]),
        gc_normalized_pa=spectrum([1, 2, 0.5, 0.5]),
        water=spectrum([1, 1, 1, 1]),
        fat=spectrum([2, 2, 2, 2]),
        adipose_reduced_scattering=BreastScatteringFit(100, 0.5),
        carcinoma_reduced_scattering=BreastScatteringFit(200, 1),
        blood_scattering=spectrum([100, 100, 100, 100]),
        blood_anisotropy=spectrum([0.7, 0.7, 0.7, 0.7]),
        adipose_g=0.8,
        carcinoma_g=0.9,
    )


def test_both_wrappers_use_kernel_with_anchored_spectra(data):
    results = select_gcau_wavelength_pairs(data)
    assert set(results) == {"relative_order", "agent_vs_background"}
    for criterion, result in results.items():
        # Hb@680=2, PA@680=1: effective GC = [2, 4, 1, 1].
        expected = select_dual_wavelength_pair(
            [680, 681, 682, 683],
            [2, 4, 1, 1],
            [[2, 1, 4, 3], [2, 1.5, 3, 4]],
            criterion=criterion,
        )
        assert result == select_gcau_wavelength_pair(data, criterion=criterion)
        assert result.admissible_pair_count == expected.admissible_pair_count
        assert result.competitor_scores == pytest.approx(expected.competitor_scores)
        assert (result.lambda_plus_nm, result.lambda_minus_nm) == (681, 683)
        assert result.score == pytest.approx(32 / 3)


def test_intersection_grid_anchoring_and_no_extrapolation(data, monkeypatch):
    data = replace(
        data,
        hb=PchipSpectrum([679, 685], [2, 3]),
        hbo2=PchipSpectrum([680.2, 683.7], [4, 5]),
        gc_normalized_pa=PchipSpectrum([680, 684], [1, 0.5]),
    )
    calls = []

    def capture(wave, target, backgrounds, *, criterion):
        calls.append((wave, target, backgrounds, criterion))
        return criterion

    evaluations = []
    evaluate = PchipSpectrum.evaluate

    def checked_evaluate(self, wave, *, extrapolation):
        assert extrapolation == "error"
        evaluations.append(self)
        return evaluate(self, wave, extrapolation=extrapolation)

    monkeypatch.setattr(selection, "select_dual_wavelength_pair", capture)
    monkeypatch.setattr(PchipSpectrum, "evaluate", checked_evaluate)
    selection.select_gcau_wavelength_pairs(data)
    assert len(calls) == 2
    assert len(evaluations) == 5  # Three grid evaluations and two anchor evaluations.
    for wave, target, backgrounds, _ in calls:
        assert_array_equal(wave, [681, 682, 683])
        # Independent linear interpolation of the two-point synthetic spectra.
        assert_allclose(target, (2 + 1 / 6) * np.array([0.875, 0.75, 0.625]))
        assert_allclose(backgrounds[0], 2 + (wave - 679) / 6)
        assert_allclose(backgrounds[1], 4 + (wave - 680.2) / 3.5)


def test_unrelated_optical_inputs_do_not_affect_selection(data):
    original = select_gcau_wavelength_pairs(data)
    # Deliberately exclude all candidate wavelengths from unrelated supports.
    changed = replace(
        data,
        water=PchipSpectrum([10, 20], [1, 2]),
        fat=PchipSpectrum([10, 20], [5, 6]),
        blood_scattering=PchipSpectrum([10, 20], [9, 10]),
        blood_anisotropy=PchipSpectrum([10, 20], [0.1, 0.2]),
        adipose_reduced_scattering=BreastScatteringFit(1, 2),
        carcinoma_reduced_scattering=BreastScatteringFit(2, 3),
        adipose_g=0.1,
        carcinoma_g=0.2,
    )
    assert select_gcau_wavelength_pairs(changed) == original


@pytest.mark.parametrize("support", [[900, 901], [681.1, 681.9]])
def test_common_support_needs_two_integer_wavelengths(data, support):
    data = replace(data, hbo2=PchipSpectrum(support, [1, 2]))
    with pytest.raises(ValueError, match="Common spectral support"):
        select_gcau_wavelength_pair(data)


@pytest.mark.parametrize("field", ["hb", "gc_normalized_pa"])
def test_anchor_must_be_in_support(data, field):
    data = replace(data, **{field: PchipSpectrum([681, 683], [1, 2])})
    with pytest.raises(ValueError, match="source support"):
        select_gcau_wavelength_pair(data)


@pytest.mark.parametrize("field", ["hb", "gc_normalized_pa"])
def test_anchor_must_be_positive(data, field):
    data = replace(data, **{field: PchipSpectrum([680, 683], [0, 2])})
    with pytest.raises(ValueError, match="positive at 680"):
        select_gcau_wavelength_pair(data)


def test_zero_coefficient_on_candidate_grid_is_rejected(data):
    data = replace(data, hbo2=PchipSpectrum([680, 683], [0, 2]))
    with pytest.raises(ValueError, match="strictly positive"):
        select_gcau_wavelength_pair(data)


def test_real_local_catalog_reference():
    """Opt in with JANUS_PA_DATA_ROOT=/path/to/janus-pa/data; never bundle data."""
    root = os.environ.get("JANUS_PA_DATA_ROOT")
    if root is None:
        pytest.skip("Set JANUS_PA_DATA_ROOT to enable the private catalog regression.")
    # Explicitly configured but missing/malformed data fail rather than skip.
    data = load_optical_data(root)
    lower = max(s.support_nm[0] for s in (data.hb, data.hbo2, data.gc_normalized_pa))
    upper = min(s.support_nm[1] for s in (data.hb, data.hbo2, data.gc_normalized_pa))
    assert (lower, upper) == (680, 970)
    results = select_gcau_wavelength_pairs(data)
    specific = results["agent_vs_background"]
    assert (specific.lambda_plus_nm, specific.lambda_minus_nm) == (810, 944)
    assert specific.score == pytest.approx(2.182, abs=5e-4)
    general = results["relative_order"]
    assert (general.lambda_plus_nm, general.lambda_minus_nm) == (810, 931)
    assert general.score == pytest.approx(1.9887827962, rel=1e-7)
    assert general.admissible_pair_count == 7998
    assert specific.admissible_pair_count == 11470

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from janus_pa.kernel.optics import (
    combine_absorption,
    molar_absorption,
    reduced_to_scattering,
)
from janus_pa.kernel.spectra import PchipSpectrum


def test_molar_absorption_and_broadcast_sum():
    assert_allclose(molar_absorption([2, 4], 3), [6, 12])
    assert_allclose(molar_absorption([[2], [4]], [1, 3]), [[2, 6], [4, 12]])
    assert_allclose(combine_absorption([6, 12], 2, [1, 3]), [9, 17])
    assert molar_absorption(2, 3).shape == ()
    assert molar_absorption(2, 0) == 0


@pytest.mark.parametrize("bad", [-1, np.nan, np.inf])
def test_absorption_invalid_inputs(bad):
    with pytest.raises(ValueError):
        molar_absorption(bad, 1)
    with pytest.raises(ValueError):
        molar_absorption(1, bad)
    with pytest.raises(ValueError):
        combine_absorption(1, bad)


def test_absorption_empty_and_overflow():
    with pytest.raises(ValueError):
        combine_absorption()
    with pytest.raises(ValueError):
        molar_absorption(1e308, 1e308)
    with pytest.raises(ValueError):
        combine_absorption(1e308, 1e308)


def test_reduced_to_total_scattering():
    assert_allclose(reduced_to_scattering([2, 3], [0, 0.75]), [2, 12])
    assert reduced_to_scattering(0, 0.9) == 0
    assert reduced_to_scattering(2, 0).shape == ()


@pytest.mark.parametrize(
    "reduced,g",
    [
        (-1, 0.5),
        (np.nan, 0),
        (np.inf, 0),
        (1, -0.1),
        (1, 1),
        (1, 1.1),
        (1, np.nan),
        (1, np.inf),
    ],
)
def test_scattering_invalid_domain(reduced, g):
    with pytest.raises(ValueError):
        reduced_to_scattering(reduced, g)


def test_pchip_values_shape_support_and_explicit_extrapolation():
    x, y = np.array([100.0, 200.0, 300.0]), np.array([0.0, 1.0, 1.0])
    spectrum = PchipSpectrum(x, y)
    # Independent Hermite result: endpoint slope 0.015, middle slope 0.
    assert_allclose(spectrum.evaluate(150), 0.6875)
    assert spectrum.evaluate(150).shape == ()
    assert_allclose(spectrum.evaluate([[100, 150], [200, 300]]), [[0, 0.6875], [1, 1]])
    with pytest.raises(ValueError, match="support"):
        spectrum.evaluate([50, 200])
    assert_allclose(spectrum.evaluate(50, extrapolation="pchip"), -0.6875)
    assert spectrum.support_nm == (100, 300)
    x[0], y[0] = 5, 8
    assert_array_equal(spectrum.wavelengths_nm, [100, 200, 300])
    assert_array_equal(spectrum.values, [0, 1, 1])
    assert not spectrum.values.flags.writeable


@pytest.mark.parametrize(
    "x,y",
    [
        ([100], [1]),
        ([100, 100], [1, 2]),
        ([200, 100], [1, 2]),
        ([0, 100], [1, 2]),
        ([100, np.nan], [1, 2]),
        ([100, 200], [1, np.inf]),
        ([100, 200], [1]),
        ([[100, 200]], [[1, 2]]),
    ],
)
def test_pchip_invalid_source(x, y):
    with pytest.raises(ValueError):
        PchipSpectrum(x, y)


@pytest.mark.parametrize("query", [np.nan, np.inf, 0, -1])
def test_pchip_invalid_queries(query):
    with pytest.raises(ValueError):
        PchipSpectrum([100, 200], [1, 2]).evaluate(query)


def test_pchip_invalid_policy():
    with pytest.raises(ValueError, match="extrapolation"):
        PchipSpectrum([100, 200], [1, 2]).evaluate(150, extrapolation="linear")

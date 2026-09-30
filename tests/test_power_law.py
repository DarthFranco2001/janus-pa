"""Analytic kernel checks use independent, invented coefficients."""

import numpy as np
import pytest
from numpy.testing import assert_allclose

from janus_pa.kernel.spectra import power_law_spectrum


def test_power_law_values_units_and_shapes():
    assert power_law_spectrum(500, 1234.567, 1.5).shape == ()
    assert power_law_spectrum(500, 1234.567, 1.5) == 1234.567
    assert_allclose(power_law_spectrum([250, 500, 1000], 8, 2), [32, 8, 2])
    assert_allclose(power_law_spectrum([680, 1360], 3, 1, 680), [3, 1.5])
    assert_allclose(power_law_spectrum([500, 1000], -2, -1), [-2, -4])


@pytest.mark.parametrize(
    "wave,a,b,reference",
    [
        (0, 1, 1, 500),
        (np.nan, 1, 1, 500),
        (500, np.inf, 1, 500),
        (500, 1, np.nan, 500),
        (500, 1, 1, 0),
        (500, 1, 1, np.inf),
        (500, [1, 2], 1, 500),
        (1, 1, 1000, 500),
    ],
)
def test_power_law_invalid_inputs_or_nonfinite_result(wave, a, b, reference):
    with pytest.raises(ValueError):
        power_law_spectrum(wave, a, b, reference)

"""Independent finite-grid checks of H5, Eq. 21 and the shared max-min score."""

from dataclasses import FrozenInstanceError
from itertools import product

import numpy as np
import pytest

from janus_pa.kernel.spectra import (
    NoAdmissiblePairError,
    select_dual_wavelength_pair,
)

CRITERIA = ("relative_order", "agent_vs_background")


@pytest.mark.parametrize(
    "criterion,minus,score,competitors,count",
    [
        ("relative_order", 1, 3.0, (3.0, 6.0), 1),
        ("agent_vs_background", 2, 6.0, (6.0, 16.0), 2),
    ],
)
def test_distinct_domains_and_optima(criterion, minus, score, competitors, count):
    # H5 admits only (0, 1); Eq. 21 additionally admits (0, 2).
    result = select_dual_wavelength_pair(
        [700, 701, 702], [4, 2, 0.5], [[2, 3, 1.5], [1, 3, 2]], criterion=criterion
    )
    assert (result.plus_index, result.minus_index) == (0, minus)
    assert (result.lambda_plus_nm, result.lambda_minus_nm) == (700, 700 + minus)
    assert result.score == score == min(competitors)
    assert result.competitor_scores == competitors
    assert result.admissible_pair_count == count
    assert result.criterion == criterion
    with pytest.raises(FrozenInstanceError):
        result.score = 0


def test_relative_order_does_not_require_cross_spectrum_dominance():
    args = ([700, 701], [0.4, 0.2], [[1, 2], [2, 3]])
    result = select_dual_wavelength_pair(*args, criterion="relative_order")
    assert (result.plus_index, result.minus_index) == (0, 1)
    assert result.score == pytest.approx(3.0)
    with pytest.raises(NoAdmissiblePairError):
        select_dual_wavelength_pair(*args, criterion="agent_vs_background")


def test_dominance_does_not_require_within_spectrum_order():
    args = ([700, 701], [2, 4], [[1, 8], [1.5, 6]])
    result = select_dual_wavelength_pair(*args, criterion="agent_vs_background")
    assert (result.plus_index, result.minus_index) == (0, 1)
    assert result.score == 2.0
    with pytest.raises(NoAdmissiblePairError):
        select_dual_wavelength_pair(*args, criterion="relative_order")


@pytest.mark.parametrize("criterion", CRITERIA)
def test_all_ordered_pairs_against_scalar_reference(criterion):
    rng = np.random.default_rng(42)
    # Integer coefficients also exercise exact equalities and score ties.
    for _ in range(25):
        wave = np.arange(700, 707)
        target = rng.integers(1, 10, size=7)
        backgrounds = rng.integers(1, 10, size=(3, 7))
        admissible = []
        for plus, minus in product(range(7), repeat=2):
            if criterion == "relative_order":
                allowed = (
                    plus != minus
                    and target[plus] > target[minus]
                    and all(b[plus] < b[minus] for b in backgrounds)
                )
            else:
                allowed = all(
                    target[plus] > b[plus] and target[minus] < b[minus]
                    for b in backgrounds
                )
            if allowed:
                score = min(
                    (target[plus] / b[plus]) * (b[minus] / target[minus])
                    for b in backgrounds
                )
                admissible.append((plus, minus, score))
        if not admissible:
            with pytest.raises(NoAdmissiblePairError):
                select_dual_wavelength_pair(
                    wave, target, backgrounds, criterion=criterion
                )
            continue
        expected = max(admissible, key=lambda pair: pair[2])
        result = select_dual_wavelength_pair(
            wave, target, backgrounds, criterion=criterion
        )
        assert (result.plus_index, result.minus_index) == expected[:2]
        assert result.score == pytest.approx(expected[2])
        assert result.admissible_pair_count == len(admissible)


@pytest.mark.parametrize(
    "criterion,target,backgrounds",
    [
        ("relative_order", [2, 2], [[1, 3]]),  # Target equality.
        ("relative_order", [4, 1], [[2, 2], [1, 3]]),  # One equal background.
        ("agent_vs_background", [2, 1], [[2, 3], [1, 2]]),  # Equality at plus.
        ("agent_vs_background", [4, 1], [[2, 1], [1, 2]]),  # Equality at minus.
    ],
)
def test_strict_equalities_are_inadmissible(criterion, target, backgrounds):
    with pytest.raises(NoAdmissiblePairError, match="No admissible pair"):
        select_dual_wavelength_pair(
            [700, 701], target, backgrounds, criterion=criterion
        )


@pytest.mark.parametrize("criterion", CRITERIA)
def test_empty_admissible_set(criterion):
    with pytest.raises(NoAdmissiblePairError):
        select_dual_wavelength_pair([700, 701], [1, 2], [[2, 4]], criterion=criterion)


@pytest.mark.parametrize("criterion", CRITERIA)
def test_exact_ties_scan_plus_then_minus(criterion):
    # Maxima (0, 3) and (1, 2): MATLAB column-major would choose (1, 2).
    result = select_dual_wavelength_pair(
        [700, 701, 702, 703],
        [4, 4, 1, 1],
        [[1, 2, 4, 2], [2, 1, 2, 4]],
        criterion=criterion,
    )
    assert (result.plus_index, result.minus_index) == (0, 3)
    assert result.score == 8.0
    # At the same plus index, the first tied minus wins.
    result = select_dual_wavelength_pair(
        [700, 701, 702], [4, 1, 1], [[1, 2, 2]], criterion=criterion
    )
    assert (result.plus_index, result.minus_index) == (0, 1)


@pytest.mark.parametrize("criterion", CRITERIA)
def test_plus_can_follow_minus_on_the_grid(criterion):
    result = select_dual_wavelength_pair(
        [700, 701], [1, 4], [[2, 1]], criterion=criterion
    )
    assert (result.plus_index, result.minus_index) == (1, 0)


@pytest.mark.parametrize(
    "wave",
    [
        [],
        [700],
        [[700, 701]],
        [701, 700],
        [700, 700],
        [0, 1],
        [-1, 1],
        [700, np.nan],
        [700, np.inf],
    ],
)
def test_invalid_wavelengths(wave):
    with pytest.raises(ValueError, match="wavelengths_nm"):
        select_dual_wavelength_pair(wave, [4, 1], [[1, 2]])


@pytest.mark.parametrize(
    "target", [[], [1], [[4, 1]], [4, 0], [4, -1], [np.nan, 1], [np.inf, 1]]
)
def test_invalid_target(target):
    with pytest.raises(ValueError, match="target"):
        select_dual_wavelength_pair([700, 701], target, [[1, 2]])


@pytest.mark.parametrize(
    "backgrounds",
    [
        [],
        [1, 2],
        [[1]],
        [[[1, 2]]],
        [[1, 0]],
        [[1, -1]],
        [[np.nan, 2]],
        [[1, np.inf]],
        [[1, 2], [0, 2]],
    ],
)
def test_invalid_backgrounds(backgrounds):
    with pytest.raises(ValueError, match="backgrounds"):
        select_dual_wavelength_pair([700, 701], [4, 1], backgrounds)


def test_unknown_criterion():
    with pytest.raises(ValueError, match="criterion"):
        select_dual_wavelength_pair([700, 701], [4, 1], [[1, 2]], criterion="unknown")

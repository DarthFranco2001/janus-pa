"""Max-min relative spectral separation on a finite, ordered wavelength grid.

The policies implement H5 and Eq. 21 of ``criterio-optimo.pdf`` respectively.
Maximizing this separation does not imply optimal detectability at a fixed
target concentration; no concentration or transport model is used here.
"""

from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray

SelectionCriterion = Literal["relative_order", "agent_vs_background"]


class NoAdmissiblePairError(ValueError):
    """The requested strict admissibility policy permits no ordered pair."""


@dataclass(frozen=True, slots=True)
class DualWavelengthSelection:
    """Selected ordered pair and scores in input background order."""

    lambda_plus_nm: float
    lambda_minus_nm: float
    score: float
    plus_index: int
    minus_index: int
    criterion: SelectionCriterion
    admissible_pair_count: int
    competitor_scores: tuple[float, ...]


def _relative_order(
    target: NDArray[np.float64], backgrounds: NDArray[np.float64], plus: int
) -> NDArray[np.bool_]:
    """H5: target rises and every background falls from minus to plus."""
    return (target[plus] > target) & np.all(
        backgrounds[:, plus, None] < backgrounds, axis=0
    )


def _agent_vs_background(
    target: NDArray[np.float64], backgrounds: NDArray[np.float64], plus: int
) -> NDArray[np.bool_]:
    """Eq. 21: target dominates at plus and every background at minus."""
    return np.all(target[plus] > backgrounds[:, plus]) & np.all(
        target < backgrounds, axis=0
    )


def select_dual_wavelength_pair(
    wavelengths_nm: ArrayLike,
    target: ArrayLike,
    backgrounds: ArrayLike,
    *,
    criterion: SelectionCriterion = "relative_order",
) -> DualWavelengthSelection:
    """Maximize min_n [(target_plus/background_n_plus)
    * (background_n_minus/target_minus)] over all admissible ordered pairs.

    The wavelength grid must be finite, positive, strictly increasing and 1-D
    with N >= 2. Target (N,) and backgrounds (K, N), K >= 1, must be finite and
    strictly positive, sampled on that same grid in compatible coefficient
    units. This function neither interpolates nor rescales the spectra.

    ``relative_order`` compares each spectrum between wavelengths (H5).
    ``agent_vs_background`` compares spectra at each wavelength (Eq. 21).
    Both use strict inequalities; neither silently imposes the other policy.
    The diagonal is inadmissible under either policy.

    Exact score ties retain the first pair in input-grid scan order: increasing
    plus index, then increasing minus index. This is not MATLAB column-major
    first-max behavior. All pairs are considered in O(N^2 K) time with O(N K)
    working memory, without a three-dimensional score tensor.

    Raises ValueError for invalid inputs or scores outside floating-point
    range, and NoAdmissiblePairError when the admissible set is empty.
    """
    policies = {
        "relative_order": _relative_order,
        "agent_vs_background": _agent_vs_background,
    }
    if criterion not in policies:
        raise ValueError("criterion must be 'relative_order' or 'agent_vs_background'.")
    wave = np.asarray(wavelengths_nm, dtype=float)
    target = np.asarray(target, dtype=float)
    backgrounds = np.asarray(backgrounds, dtype=float)
    if wave.ndim != 1 or wave.size < 2:
        raise ValueError("wavelengths_nm must be 1-D with at least two points.")
    if not np.all(np.isfinite(wave)) or np.any(wave <= 0):
        raise ValueError("wavelengths_nm must be finite and positive.")
    if np.any(np.diff(wave) <= 0):
        raise ValueError("wavelengths_nm must be strictly increasing.")
    if target.shape != wave.shape:
        raise ValueError("target must have shape (N,).")
    if (
        backgrounds.ndim != 2
        or backgrounds.shape[0] < 1
        or backgrounds.shape[1] != wave.size
    ):
        raise ValueError("backgrounds must have shape (K, N) with K >= 1.")
    for name, values in (("target", target), ("backgrounds", backgrounds)):
        if not np.all(np.isfinite(values)) or np.any(values <= 0):
            raise ValueError(f"{name} must be finite and strictly positive.")

    policy = policies[criterion]
    best_score = -np.inf
    best_pair = None
    count = 0
    for plus in range(wave.size):
        minus = np.flatnonzero(policy(target, backgrounds, plus))
        count += minus.size
        if minus.size == 0:
            continue
        try:
            with np.errstate(over="raise", divide="raise", invalid="raise"):
                competitor_scores = (target[plus] / backgrounds[:, plus, None]) * (
                    backgrounds[:, minus] / target[minus]
                )
        except FloatingPointError as error:
            raise ValueError("Spectral scores exceed floating-point range.") from error
        scores = np.min(competitor_scores, axis=0)
        winner = int(np.argmax(scores))
        if scores[winner] > best_score:
            best_score = float(scores[winner])
            best_pair = (plus, int(minus[winner]))
            best_competitors = tuple(float(s) for s in competitor_scores[:, winner])

    if best_pair is None:
        raise NoAdmissiblePairError(f"No admissible pair for criterion {criterion!r}.")
    plus, minus = best_pair
    return DualWavelengthSelection(
        lambda_plus_nm=float(wave[plus]),
        lambda_minus_nm=float(wave[minus]),
        score=best_score,
        plus_index=plus,
        minus_index=minus,
        criterion=criterion,
        admissible_pair_count=int(count),
        competitor_scores=best_competitors,
    )

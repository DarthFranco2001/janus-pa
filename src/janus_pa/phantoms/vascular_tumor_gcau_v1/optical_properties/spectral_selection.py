"""GC spectral selection before optical composition and transport."""

import numpy as np
from numpy.typing import NDArray

from janus_pa.kernel.spectra import (
    DualWavelengthSelection,
    SelectionCriterion,
    select_dual_wavelength_pair,
)

from .composition import OpticalData


def _selection_spectra(
    data: OpticalData,
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Sample the common support at integer nm; preserve Hb@680 anchoring."""
    spectra = (data.hb, data.hbo2, data.gc_normalized_pa)
    lower = np.ceil(max(s.support_nm[0] for s in spectra))
    upper = np.floor(min(s.support_nm[1] for s in spectra))
    if upper - lower < 1:
        raise ValueError(
            "Common spectral support must contain at least two integer nm."
        )
    wave = np.arange(lower, upper + 1, 1.0)
    hb, hbo2, pa = (s.evaluate(wave, extrapolation="error") for s in spectra)
    # Same effective reference as composition.py; concentrations are not used.
    hb_anchor = data.hb.evaluate(680.0, extrapolation="error")
    pa_anchor = data.gc_normalized_pa.evaluate(680.0, extrapolation="error")
    if hb_anchor <= 0 or pa_anchor <= 0:
        raise ValueError("Hb and GC normalized PA must be positive at 680 nm.")
    gc_kappa = hb_anchor * pa / pa_anchor
    return wave, gc_kappa, np.stack((hb, hbo2))


def select_gcau_wavelength_pair(
    data: OpticalData,
    *,
    criterion: SelectionCriterion = "relative_order",
) -> DualWavelengthSelection:
    """Select effective GC against Hb/HbO2 using the generic kernel selector.

    The candidate grid is the integer-nm intersection of their three supports
    (680--970 nm for the current catalog), evaluated without extrapolation.
    GC uses kappa_Hb(680) * PA(lambda) / PA(680), matching the phantom's current
    Hb@680 reference rule. No optical-composition parameters enter selection.
    Competitor scores are returned in Hb, HbO2 order. Maximizing relative
    separation does not guarantee optimal detectability at fixed loading.
    """
    return select_dual_wavelength_pair(*_selection_spectra(data), criterion=criterion)


def select_gcau_wavelength_pairs(
    data: OpticalData,
) -> dict[SelectionCriterion, DualWavelengthSelection]:
    """Evaluate both policies on the same spectra, sampled only once.

    Raises NoAdmissiblePairError if either policy has an empty admissible set;
    use select_gcau_wavelength_pair to request just one policy.
    """
    spectra = _selection_spectra(data)
    return {
        criterion: select_dual_wavelength_pair(*spectra, criterion=criterion)
        for criterion in ("relative_order", "agent_vs_background")
    }

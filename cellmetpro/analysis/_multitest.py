"""NaN-aware multiple-testing correction.

``statsmodels.stats.multitest.multipletests`` returns NaN for *every* entry as
soon as one input p-value is NaN. COMPASS outputs legitimately contain NaN
(blocked reactions, failed solves, constant features), so correction must be
applied to the finite p-values only, with NaN kept in place for the rest.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests


def adjust_pvalues(
    pvalues: Sequence[float] | np.ndarray | pd.Series,
    method: str = "fdr_bh",
) -> np.ndarray:
    """Adjust p-values for multiple testing, ignoring NaN entries.

    Parameters
    ----------
    pvalues : array-like
        Raw p-values. NaN entries are excluded from the correction (they do
        not count towards the number of tests) and stay NaN in the output.
    method : str, default ``"fdr_bh"``
        Any method accepted by ``statsmodels`` ``multipletests``.

    Returns
    -------
    np.ndarray
        Adjusted p-values, same length and order as the input.
    """
    p = np.asarray(pvalues, dtype=float)
    adjusted = np.full(p.shape, np.nan)
    finite = np.isfinite(p)
    if finite.any():
        _, adjusted[finite], _, _ = multipletests(p[finite], method=method)
    return adjusted

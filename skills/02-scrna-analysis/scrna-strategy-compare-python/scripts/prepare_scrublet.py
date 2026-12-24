"""Resolve continuous Scrublet scores for one capture before subsetting cells for plots."""
import numpy as np
import pandas as pd
from scipy import sparse


def capture_scrublet(cell_ids, *, existing=None, filtered=None, expected_doublet_rate=None, seed=None, **options):
    """Use a verified score Series or run Scanpy on one complete, uncorrected filtered AnnData.

    Supply globally unique cell IDs, including the capture prefix when needed. Only
    the requested IDs are returned, in their original order. Never change the cell set.
    """
    ids = pd.Index(cell_ids)
    if not len(ids) or not ids.is_unique or ids.hasnans or "" in ids:
        raise ValueError("Expected unique, nonempty target cell IDs")
    if existing is not None:
        if not isinstance(existing, pd.Series) or existing.name not in ("scrublet", "doublet_score"):
            raise ValueError("Provide a verified Scrublet score Series named scrublet or doublet_score")
        source = existing.index
    else:
        if filtered is None or expected_doublet_rate is None or seed is None:
            raise ValueError("Missing complete filtered counts, expected_doublet_rate or seed for Scrublet")
        if not 0 < expected_doublet_rate < 1:
            raise ValueError("expected_doublet_rate must be between zero and one")
        source = filtered.obs_names
    if not source.is_unique or source.hasnans or "" in source or not ids.isin(source).all():
        raise ValueError("Scrublet cell IDs must uniquely cover all target cells in the capture")
    if existing is None:
        values = filtered.X.data if sparse.issparse(filtered.X) else np.asarray(filtered.X)
        if not np.isfinite(values).all() or (values < 0).any() or not np.equal(values, np.floor(values)).all():
            raise ValueError("Scrublet requires unnormalized integer RNA counts")
        import scanpy as sc
        scored = sc.pp.scrublet(filtered, expected_doublet_rate=expected_doublet_rate,
                                random_state=seed, copy=True, **options)
        if not scored.obs_names.equals(source):
            raise ValueError("Scrublet changed the capture cell IDs")
        existing = scored.obs["doublet_score"]
    scores = existing.loc[ids]
    if pd.api.types.is_bool_dtype(scores.dtype):
        raise ValueError("Expected continuous Scrublet scores, not doublet calls")
    scores = scores.astype(float).rename("scrublet")
    if not scores.between(0, 1).all():
        raise ValueError("Missing or invalid Scrublet scores")
    return scores

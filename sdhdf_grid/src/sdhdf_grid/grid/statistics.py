"""Per-pixel robust statistics over a stack of contributing spectra.

Ports `MBGridder::formRow` (`code/atnf/apps/pksgridzilla/MBGridder.cc`,
lines ~3182-3380). The original grids one output channel at a time, looping
pixels then contributing spectra; here the same computation is reorganized
to run vectorized over all channels at once for a given pixel's stack (valid
because the spatial weight is channel-independent -- only per-channel
flagging varies, which is handled via a per-element weight of 0 rather than
a separate NaN/flag pass).

Unlike the C code's `cBlankVal` magic-number sentinel, unfilled pixels/
channels are represented as NaN throughout -- `astropy.io.fits` writes NaN
natively for float data, so no BLANK-keyword bookkeeping is needed.

MVP statistics: WGTMED (default), MEDIAN, MEAN, SUM, RSS, NSPECTRA, FLAGRATE.
MEANSN, RMS, QUARTILE, WGTSUM, WGTRSS, BEAMSUM, BEAMRSS are diagnostic/
stretch statistics, deferred per the plan (they reuse the same stack-building
machinery, so adding them later is cheap).
"""

from __future__ import annotations

import numpy as np

STAT_WGTMED = "WGTMED"
STAT_MEDIAN = "MEDIAN"
STAT_MEAN = "MEAN"
STAT_SUM = "SUM"
STAT_RSS = "RSS"
STAT_NSPECTRA = "NSPECTRA"
STAT_FLAGRATE = "FLAGRATE"

_MVP_STATISTICS = {
    STAT_WGTMED,
    STAT_MEDIAN,
    STAT_MEAN,
    STAT_SUM,
    STAT_RSS,
    STAT_NSPECTRA,
    STAT_FLAGRATE,
}

#: Statistics for which per-pixel clip-fraction trimming is skipped, because
#: they are already robust to outliers (MBGridder.cc:3269-3272).
_SKIP_CLIP = {STAT_WGTMED, STAT_MEDIAN}


def _weighted_median(values: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """Weighted median along axis 0. `values`/`weights` share shape
    (n_contrib, n_channels); returns shape (n_channels,).

    Definition: sort by value, take the value at which cumulative weight
    first reaches half the total weight. This is a standard weighted-median
    definition; it is not necessarily bit-identical to AIPS++'s internal
    `median()` routine (source not available to port directly), but is
    functionally equivalent for the purpose of robust gridding.
    """
    order = np.argsort(values, axis=0)
    sorted_vals = np.take_along_axis(values, order, axis=0)
    sorted_w = np.take_along_axis(weights, order, axis=0)

    cumw = np.cumsum(sorted_w, axis=0)
    total = cumw[-1]
    half = total / 2.0

    reached = cumw >= half
    # First index (along axis 0) where the cumulative weight reaches half.
    idx = np.argmax(reached, axis=0)
    result = np.take_along_axis(sorted_vals, idx[np.newaxis, :], axis=0)[0]

    result = np.where(total > 0.0, result, np.nan)
    return result


def _clip_by_residual(
    values: np.ndarray, weights: np.ndarray, clip_fraction: float
) -> tuple[np.ndarray, np.ndarray]:
    """Trim the `clip_fraction` of contributions furthest from the per-
    channel median (MBGridder.cc:3268-3294). Trimmed entries get weight 0."""
    n_contrib = values.shape[0]
    med = np.nanmedian(np.where(weights != 0, values, np.nan), axis=0)
    resid = np.abs(values - med)
    resid = np.where(weights != 0, resid, np.inf)

    order = np.argsort(resid, axis=0)
    n_good = max(1, int((1.0 - clip_fraction) * n_contrib + 0.5))

    keep_rank = np.argsort(order, axis=0)  # rank of each original row
    keep_mask = keep_rank < n_good

    return values, np.where(keep_mask, weights, 0.0)


def grid_statistic(
    values: np.ndarray,
    weights: np.ndarray,
    statistic: str = STAT_WGTMED,
    clip_fraction: float = 0.0,
) -> np.ndarray:
    """Compute the requested statistic per channel for one output pixel.

    Args:
        values: (n_contrib, n_channels) flux values contributing to this
            pixel (NaN where flagged).
        weights: (n_contrib, n_channels) or (n_contrib,) total weight
            (data * beam * kernel) for each contribution; 0 excludes it.
        statistic: one of the MVP statistics.
        clip_fraction: fraction of contributions to trim by residual-from-
            median, applied unless `statistic` is WGTMED/MEDIAN (already
            robust).

    Returns:
        (n_channels,) array, NaN where no data contributed.
    """
    statistic = statistic.upper()
    if statistic not in _MVP_STATISTICS:
        msg = f"Statistic {statistic!r} is not implemented (MVP set: {sorted(_MVP_STATISTICS)})"
        raise NotImplementedError(msg)

    values = np.atleast_2d(values)
    weights = np.asarray(weights, dtype=float)
    if weights.ndim == 1:
        weights = weights[:, np.newaxis]
    weights = np.broadcast_to(weights, values.shape).astype(float)

    # NaN (flagged) values never contribute, regardless of weight.
    weights = np.where(np.isnan(values), 0.0, weights)
    # != 0, not > 0: GAUSSBESSEL sidelobe weights are negative and still
    # contribute (statistics restricted to MEAN for that kernel by Gridder).
    values = np.where(weights != 0.0, values, 0.0)  # avoid NaN propagation in sums

    n_contrib_valid = np.sum(weights != 0.0, axis=0)

    if statistic == STAT_NSPECTRA:
        return n_contrib_valid.astype(float)

    if statistic == STAT_FLAGRATE:
        n_total = values.shape[0]
        n_flagged = n_total - n_contrib_valid
        with np.errstate(invalid="ignore", divide="ignore"):
            rate = 100.0 * n_flagged / n_total
        return rate

    if clip_fraction > 0.0 and statistic not in _SKIP_CLIP and values.shape[0] > 1:
        values, weights = _clip_by_residual(values, weights, clip_fraction)

    total_w = np.sum(weights, axis=0)

    if statistic == STAT_WGTMED:
        return _weighted_median(values, weights)

    if statistic == STAT_MEDIAN:
        masked = np.where(weights > 0, values, np.nan)
        masked_w = np.where(weights > 0, weights, np.nan)
        num = np.nanmedian(masked_w * masked, axis=0)
        den = np.nanmedian(masked_w, axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            return num / den

    if statistic == STAT_MEAN:
        with np.errstate(invalid="ignore", divide="ignore"):
            result = np.sum(weights * values, axis=0) / total_w
        return np.where(total_w > 0.0, result, np.nan)

    if statistic == STAT_SUM:
        result = np.sum(weights * values, axis=0)
        return np.where(total_w > 0.0, result, np.nan)

    if statistic == STAT_RSS:
        result = np.sqrt(np.sum((weights * values) ** 2, axis=0))
        return np.where(total_w > 0.0, result, np.nan)

    msg = f"Unhandled statistic {statistic!r}"
    raise AssertionError(msg)

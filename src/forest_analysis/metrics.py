"""Vectorized ecosystem metrics with explicit missing-data policies."""
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

FloatArray = NDArray[np.float64]


def finite_mean(values: ArrayLike, axis: int | None = None) -> FloatArray:
    """Compute an unweighted mean over finite observations only.

    Empty or entirely missing slices return NaN. No fixed sample count
    or time weighting is assumed.
    """
    data = np.asarray(values, dtype=float)
    valid = np.isfinite(data)
    count = valid.sum(axis=axis)
    total = np.where(valid, data, 0.0).sum(axis=axis)
    return np.divide(total, count, out=np.full(np.shape(total), np.nan),
                     where=count > 0)


def safe_ratio(numerator: ArrayLike, denominator: ArrayLike) -> FloatArray:
    """Divide equal-shaped arrays only where inputs are finite and denominator positive."""
    a, b = np.asarray(numerator, dtype=float), np.asarray(denominator, dtype=float)
    if a.shape != b.shape:
        raise ValueError("Ratio inputs must have identical shapes.")
    valid = np.isfinite(a) & np.isfinite(b) & (b > 0)
    return np.divide(a, b, out=np.full(a.shape, np.nan), where=valid)


def pft_water_use_efficiency(
    gpp: ArrayLike, transpiration: ArrayLike, fraction: ArrayLike,
    *, normalize_gpp: bool, unit_scale: float = 1.0,
) -> FloatArray:
    """Compute the ratio of equally weighted PFT means along axis zero.

    Inputs must share shape (PFT, ...). Transpiration is divided by
    vegetation fraction; GPP normalization is explicit because the
    historical figure scripts use two different conventions.
    Only PFTs with jointly valid GPP, transpiration and fraction contribute.
    unit_scale multiplies the final ratio; units must be verified by the caller.
    """
    g, t, f = (np.asarray(v, dtype=float) for v in (gpp, transpiration, fraction))
    if g.ndim < 1 or not g.shape[0] or g.shape != t.shape or g.shape != f.shape:
        raise ValueError("Expected matching nonempty PFT-first arrays.")
    if not np.isfinite(unit_scale) or unit_scale <= 0:
        raise ValueError("Unit scale must be finite and positive.")
    if np.any(np.isfinite(f) & ((f < 0) | (f > 1))):
        raise ValueError("Vegetation fractions must lie between zero and one.")
    tn = safe_ratio(t, f)
    gn = safe_ratio(g, f) if normalize_gpp else g
    valid = np.isfinite(gn) & np.isfinite(tn) & (tn > 0) & (f > 0)
    return safe_ratio(finite_mean(np.where(valid, gn, np.nan), axis=0),
                      finite_mean(np.where(valid, tn, np.nan), axis=0)) * unit_scale


def iqr_filter(values: ArrayLike, *, multiplier: float = 1.5,
               exclude_zero: bool = False) -> tuple[float, float, FloatArray]:
    """Return lower/upper Tukey fences and retained finite values.

    Boundaries are inclusive, so constant arrays are retained. Zero
    exclusion is optional and must reflect the scientific question.
    """
    if not np.isfinite(multiplier) or multiplier < 0:
        raise ValueError("IQR multiplier must be finite and nonnegative.")
    data = np.asarray(values, dtype=float).ravel()
    data = data[np.isfinite(data) & ((data != 0) if exclude_zero else True)]
    if not data.size:
        return float("nan"), float("nan"), data
    q1, q3 = np.percentile(data, [25, 75])
    lower, upper = q1 - multiplier*(q3-q1), q3 + multiplier*(q3-q1)
    return float(lower), float(upper), data[(data >= lower) & (data <= upper)]


def exceedance_frequency(values: ArrayLike, threshold: float = 20.0,
                         *, axis: int = 0) -> FloatArray:
    """Return the fraction of finite samples strictly exceeding a threshold.

    Missing observations are excluded from the denominator; this is not
    a fixed 365-day annual frequency. Caller supplies consistent units.
    """
    if not np.isfinite(threshold):
        raise ValueError("Threshold must be finite.")
    data = np.asarray(values, dtype=float)
    valid = np.isfinite(data)
    count = valid.sum(axis=axis)
    hits = (valid & (data > threshold)).sum(axis=axis)
    return np.divide(hits, count, out=np.full(np.shape(hits), np.nan), where=count > 0)


@dataclass(frozen=True)
class ModelScores:
    """Paired model evaluation metrics; bias is modeled minus observed."""
    count: int
    bias: float
    rmse: float
    r2: float


def evaluate_model(observed: ArrayLike, modeled: ArrayLike) -> ModelScores:
    """Evaluate finite, positionally paired observations and predictions.

    R² is 1 minus residual sum of squares divided by observed total sum
    of squares. It is undefined for constant or fewer than two observations.
    """
    a, b = np.asarray(observed, dtype=float), np.asarray(modeled, dtype=float)
    if a.shape != b.shape:
        raise ValueError("Observed and modeled arrays must have identical shapes.")
    valid = np.isfinite(a) & np.isfinite(b)
    a, b = a[valid], b[valid]
    if not a.size:
        return ModelScores(0, np.nan, np.nan, np.nan)
    error = b-a
    ss_total = np.sum((a-a.mean())**2)
    r2 = 1-np.sum(error**2)/ss_total if a.size > 1 and ss_total > 0 else np.nan
    return ModelScores(int(a.size), float(error.mean()),
                       float(np.sqrt(np.mean(error**2))), float(r2))

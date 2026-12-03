"""Spatial grid construction and positionally aligned sampling."""
import numpy as np
import pandas as pd
from numpy.typing import ArrayLike, NDArray


def inventory_grid(table: pd.DataFrame, shape: tuple[int, int],
                   *, x: str = "Ave_x", y: str = "Ave_y",
                   value: str = "Ave_VOL_HA") -> NDArray[np.float64]:
    """Map one-based inventory grid indices to a dense array.

    Missing cells remain NaN. Duplicate coordinates are rejected rather
    than silently selecting a record or inventing an aggregation policy.
    """
    if len(shape) != 2 or any(n <= 0 for n in shape):
        raise ValueError("Expected two positive grid dimensions.")
    raw = table[[x, y]].to_numpy(dtype=float)
    if not np.isfinite(raw).all() or not np.equal(raw, np.floor(raw)).all():
        raise ValueError("Grid coordinates must be finite integers.")
    cols, rows = raw.astype(int).T
    if np.any((cols < 1) | (cols > shape[1]) | (rows < 1) | (rows > shape[0])):
        raise ValueError("Inventory coordinates outside grid.")
    if table.duplicated([x, y]).any() or len(set(zip(cols, rows))) != len(rows):
        raise ValueError("Duplicate inventory coordinates.")
    data = table[value].to_numpy(dtype=float)
    result = np.full(shape, np.nan)
    result[rows-1, cols-1] = np.where(np.isfinite(data), data, np.nan)
    return result


def paired_samples(*arrays: ArrayLike, mask: ArrayLike | None = None) -> tuple[NDArray, ...]:
    """Return flattened arrays using one shared finite-value and optional boolean mask.

    Inputs must already be spatially aligned; identical shapes alone
    cannot establish geographic alignment.
    """
    if not arrays:
        raise ValueError("At least one array is required.")
    data = tuple(np.asarray(a, dtype=float) for a in arrays)
    if any(a.shape != data[0].shape for a in data):
        raise ValueError("Sample arrays must have identical shapes.")
    valid = np.logical_and.reduce([np.isfinite(a) for a in data])
    if mask is not None:
        selection = np.asarray(mask)
        if selection.shape != valid.shape or selection.dtype != np.bool_:
            raise ValueError("Mask must be boolean and match sample shape.")
        valid &= selection
    return tuple(a[valid] for a in data)

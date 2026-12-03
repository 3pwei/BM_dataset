"""Coordinate-aware NetCDF aggregation without persistent open handles."""
from pathlib import Path
from collections.abc import Sequence

import numpy as np
import xarray as xr


def mean_netcdf_fields(paths: Sequence[str | Path], variable: str,
                       *, select: dict[str, int] | None = None) -> xr.DataArray:
    """Average one selected field per file with exact index alignment.

    Each file contributes equally. Missing and infinite values are excluded
    per cell; no calendar weighting, regridding or unit conversion is implicit.
    Non-index coordinates must also agree. Inputs are loaded before closing.
    """
    if not paths:
        raise ValueError("At least one NetCDF input is required.")
    fields = []
    for path in paths:
        with xr.open_dataset(path, decode_times=False) as dataset:
            field = dataset[variable].isel(select or {}, drop=True).load()
            if fields:
                first = fields[0]
                if field.dims != first.dims or field.shape != first.shape:
                    raise ValueError("Field dimensions or shapes differ.")
                if set(field.coords) != set(first.coords) or any(
                    not field.coords[k].equals(first.coords[k]) for k in first.coords
                ):
                    raise ValueError("Field coordinates differ.")
                if field.attrs.get("units") != first.attrs.get("units"):
                    raise ValueError("Field units differ.")
            fields.append(field)
    stack = xr.concat(fields, dim="__sample", join="exact")
    result = stack.where(np.isfinite(stack)).mean("__sample", skipna=True, keep_attrs=True)
    return result

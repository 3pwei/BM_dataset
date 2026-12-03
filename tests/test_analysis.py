import numpy as np
import pandas as pd
import pytest
import xarray as xr

from forest_analysis import (
    evaluate_model, exceedance_frequency, finite_mean, inventory_grid,
    iqr_filter, mean_netcdf_fields, paired_samples, pft_water_use_efficiency,
    safe_ratio,
)


def test_mean_and_missing():
    np.testing.assert_allclose(finite_mean([[2, np.nan], [4, np.inf]], axis=0),
                               [3, np.nan], equal_nan=True)
    assert finite_mean([5]) == 5


def test_ratio():
    np.testing.assert_allclose(safe_ratio([4, 2, 1], [2, 0, -1]),
                               [2, np.nan, np.nan], equal_nan=True)
    with pytest.raises(ValueError):
        safe_ratio([1], [1, 2])


def test_wue_conventions():
    g, t, f = [[4], [8]], [[2], [4]], [[.5], [.5]]
    np.testing.assert_allclose(pft_water_use_efficiency(g,t,f,normalize_gpp=True), [2])
    np.testing.assert_allclose(pft_water_use_efficiency(g,t,f,normalize_gpp=False), [1])
    np.testing.assert_allclose(pft_water_use_efficiency(g,t,f,normalize_gpp=True,unit_scale=.1), [.2])


def test_wue_missing_and_invalid_fraction():
    np.testing.assert_allclose(pft_water_use_efficiency([[4],[8]], [[2],[4]], [[.5],[0]],
                                                       normalize_gpp=True), [2])
    with pytest.raises(ValueError):
        pft_water_use_efficiency([1],[1],[1.1],normalize_gpp=True)


def test_iqr():
    lo, hi, data = iqr_filter([0, 1, 1, 1, 1, 100, np.nan, np.inf], exclude_zero=True)
    assert lo == hi == 1
    np.testing.assert_array_equal(data, [1,1,1,1])
    assert iqr_filter([np.nan])[2].size == 0
    np.testing.assert_array_equal(iqr_filter([0,0])[2], [0,0])


def test_frequency():
    np.testing.assert_allclose(exceedance_frequency([[21, np.nan], [20, np.inf], [30, np.nan]]),
                               [2/3, np.nan], equal_nan=True)


def test_inventory_order_and_duplicates():
    table = pd.DataFrame({"Ave_x":[2,1], "Ave_y":[2,1], "Ave_VOL_HA":[10,20]})
    np.testing.assert_allclose(inventory_grid(table,(2,2)), [[20,np.nan],[np.nan,10]], equal_nan=True)
    with pytest.raises(ValueError):
        inventory_grid(pd.concat([table,table]),(2,2))
    with pytest.raises(ValueError):
        inventory_grid(table.assign(Ave_x=[0,1]),(2,2))


def test_shared_mask_and_scores():
    a,b = paired_samples([1,np.nan,3,4],[2,2,np.nan,4])
    np.testing.assert_array_equal(a,[1,4])
    np.testing.assert_array_equal(b,[2,4])
    score = evaluate_model(a,b)
    assert score.count == 2 and score.bias == .5
    assert score.rmse == pytest.approx(np.sqrt(.5))
    assert score.r2 == pytest.approx(1-1/4.5)
    assert np.isnan(evaluate_model([1,1],[2,2]).r2)
    assert evaluate_model([np.nan],[1]).count == 0


def test_netcdf_mean_and_alignment(tmp_path):
    paths = []
    for i, values in enumerate(([2.,np.nan],[4.,8.])):
        path = tmp_path/f"{i}.nc"
        xr.Dataset({"v":("x",values)},coords={"x":[0,1]}).to_netcdf(path)
        paths.append(path)
    np.testing.assert_allclose(mean_netcdf_fields(paths,"v").values,[3,8])
    xr.Dataset({"v":("x",[4.,8.])},coords={"x":[1,2]}).to_netcdf(paths[1])
    with pytest.raises(ValueError,match="coordinates"):
        mean_netcdf_fields(paths,"v")

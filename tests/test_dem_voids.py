"""The voids of the terrain tiles, declared by the file or not."""

import math

import numpy as np
import pandas as pd
import pytest

import metrictrails as mt


@pytest.mark.filterwarnings("ignore:.*in its voids")
@pytest.mark.parametrize("declared", [True, False])
def test_voids(declared, tmp_path):
    """A synthetic tile of 5 m with a void 40 cells wide, in the cache of get_dem()."""
    rasterio = pytest.importorskip("rasterio")
    z, tx, ty = 14, 15155, 9493
    half = 20037508.342789244
    side = 2 * half / 2 ** z
    values = np.full((512, 512), 5, dtype="float32")
    values[:, 236:276] = -32768
    with rasterio.open(tmp_path / f"metrictrails_dem_{z}_{tx}_{ty}.tif", "w", driver="GTiff", height=512, width=512,
                       count=1, dtype="float32", crs="EPSG:3857", nodata=-32768 if declared else None,
                       transform=rasterio.transform.from_origin(-half + tx * side, half - ty * side,
                                                                side / 512, side / 512)) as dst:
        dst.write(values, 1)
    s = pd.DataFrame({"lon": (tx + np.linspace(0.3, 0.7, 205)) / 2 ** z * 360 - 180,
                      "lat": math.degrees(math.atan(math.sinh(math.pi * (1 - 2 * (ty + 0.5) / 2 ** z))))})
    ele = mt.ele_correction(s, dem=mt.get_dem(s, buffer=50, cache_dir=str(tmp_path)))["ele"]
    assert 37 <= ele.isna().sum() <= 41
    np.testing.assert_allclose(ele.dropna(), 5, atol=1e-6)


WATER = np.full(512, 5.0)
WATER[120:125] = [-14940, -13924, -9856, -4773, -690]  # a ramp from a void
WATER[160] = -60  # a shallower isolated cell
LAKE = np.full(512, 2000.0)
LAKE[160] = 1500
# the shore of the Dead Sea, slopes of 30 m per cell and a cliff of 200 m
RELIEF = np.concatenate([np.full(200, -430.0), np.arange(-400.0, 21, 30), np.full(85, 20.0), np.full(212, 220.0)])


@pytest.mark.filterwarnings("ignore:.*in its voids")
@pytest.mark.parametrize("profile, low, high, complete", [(WATER, 5, 5, False), (LAKE, 2000, 2000, False),
                                                          (RELIEF, -430, 220, True)])
def test_contaminated_cells(profile, low, high, complete, tmp_path):
    """Cells contaminated by voids are dropped, steep terrain is kept."""
    rasterio = pytest.importorskip("rasterio")
    z, tx, ty = 14, 15155, 9493
    half = 20037508.342789244
    side = 2 * half / 2 ** z
    with rasterio.open(tmp_path / f"metrictrails_dem_{z}_{tx}_{ty}.tif", "w", driver="GTiff", height=512, width=512,
                       count=1, dtype="float32", crs="EPSG:3857",
                       transform=rasterio.transform.from_origin(-half + tx * side, half - ty * side,
                                                                side / 512, side / 512)) as dst:
        dst.write(np.tile(profile, (512, 1)).astype("float32"), 1)
    s = pd.DataFrame({"lon": (tx + np.linspace(0.1, 0.9, 820)) / 2 ** z * 360 - 180,
                      "lat": math.degrees(math.atan(math.sinh(math.pi * (1 - 2 * (ty + 0.5) / 2 ** z))))})
    ele = mt.ele_correction(s, dem=mt.get_dem(s, buffer=50, cache_dir=str(tmp_path)))["ele"]
    np.testing.assert_allclose([ele.min(), ele.max()], [low, high], atol=1e-3)
    if complete:
        assert not ele.isna().any()

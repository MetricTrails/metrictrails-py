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

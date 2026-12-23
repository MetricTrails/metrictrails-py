"""The Copernicus DEM reader against R, on a made-up terrain.

tests/dem/expected.json is a copy of the one of metrictrails-js (test/dem/make_expected.R).
"""

import json
import math
import os

import numpy as np
import pandas as pd
import pytest

import metrictrails as mt
from metrictrails.dem import _copernicus_dem

with open(os.path.join(os.path.dirname(__file__), "dem", "expected.json")) as fh:
    EXPECTED = json.load(fh)
FAR = EXPECTED.pop("far")


def fake(south, west, rows, cols):
    if (south, west) == (-34, -73):
        return None
    width = 2400 if south >= 50 or south < -50 else 3600
    col0 = min(math.floor(cols[0] * width), width - 1)
    col1 = min(math.ceil(cols[1] * width), width - 1)
    i, j = np.arange(rows[0], rows[1] + 1), np.arange(col0, col1 + 1)
    v = (np.outer(np.sin((south + 1 - i / 3600) * 300), np.cos((west + j / width) * 250)) * 200 + 500
         + (i[:, None] * 7919 + j[None, :] * 104729) % 17 / 4)
    if south == -34:
        v[(i >= 1000) & (i < 1010)] = np.nan
    return v, width, col0


@pytest.mark.filterwarnings("ignore:.*empty cells")
@pytest.mark.parametrize("kind,smooth", [("raw", 0), ("smooth", 30)])
@pytest.mark.parametrize("name", EXPECTED)
def test_copernicus(name, kind, smooth):
    s = pd.DataFrame(EXPECTED[name], dtype=float)
    ele = mt.ele_correction(s[["lon", "lat"]], dem=_copernicus_dem(s, buffer=100, smooth=smooth, read=fake))["ele"]
    np.testing.assert_allclose(ele, s[kind], rtol=0, atol=1e-6)


@pytest.mark.filterwarnings("ignore:.*empty cells")
@pytest.mark.parametrize("kind,extract,pos_error", [("fitted", "bilinear", 10), ("direct", "bilinear", 0), ("nearest", "simple", 0)])
def test_far_apart(monkeypatch, kind, extract, pos_error):
    monkeypatch.setattr("metrictrails.dem._read_copernicus", fake)
    s = pd.DataFrame(FAR, dtype=float)
    np.testing.assert_allclose(mt.ele_correction(s, extract=extract, pos_error=pos_error)["ele"], s[kind], rtol=0, atol=1e-6)


def test_get_dem_is_projected(monkeypatch):
    pytest.importorskip("rasterio")
    monkeypatch.setattr("metrictrails.dem._read_copernicus", fake)
    s = pd.DataFrame(EXPECTED["santiago"], dtype=float)
    dem = mt.get_dem(s, buffer=20)
    assert dem.crs == "EPSG:32719" and dem.xres == 1 and dem.xmin % 1 == 0 and dem.ymax % 1 == 0
    ele = mt.ele_correction(s[["lon", "lat"]], dem=dem)["ele"]
    assert np.abs(ele - mt.ele_correction(s[["lon", "lat"]], pos_error=0)["ele"]).max() < 0.1
    assert mt.get_dem(s, res=None).xres > 20
    with pytest.warns(UserWarning, match="ignored"):
        mt.get_dem(s, z=14, res=30)

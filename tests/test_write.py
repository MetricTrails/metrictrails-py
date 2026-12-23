"""write_stream() against the files that R writes, its round trip, and the voids of the terrain tiles.

tests/readers/written.* are made by make_expected.R (same folder).
"""

import math
import os

import numpy as np
import pandas as pd
import pytest

import metrictrails as mt

HERE = os.path.join(os.path.dirname(__file__), "readers")
SENSORS = {"gpx": ["hr", "cad", "atemp", "power"], "tcx": ["hr", "cad", "power"],
           "kml": ["hr", "cad", "atemp", "power"]}


@pytest.fixture
def stream():
    s = mt.read_stream(mt.extdata("gpx_activity.gpx")).iloc[:60].copy()
    s["segment"] = np.repeat([1, 2], 30)
    s["timestamp"] = s["timestamp"] + pd.Timedelta(milliseconds=250)
    s["power"] = 200.0 + np.arange(1, 61)
    s.loc[4, "hr"] = np.nan
    s.loc[6, "ele"] = np.nan
    return s


@pytest.mark.parametrize("fmt", SENSORS)
def test_write(stream, fmt, tmp_path):
    file = str(tmp_path / f"x.{fmt}")
    mt.write_stream(stream, file, name="Loop <1> & back", desc="MT-5")
    with open(os.path.join(HERE, f"written.{fmt}"), encoding="utf-8") as fh:
        assert open(file, encoding="utf-8").read() == fh.read()
    back = mt.read_stream(file, type="track")
    assert set(back.columns) == {"lon", "lat", "ele", "timestamp", "segment", *SENSORS[fmt]}
    offset = pd.to_datetime(back["timestamp"], utc=True) - pd.to_datetime(stream["timestamp"], utc=True)
    assert offset.dt.total_seconds().abs().max() < 1e-6
    for c in set(back.columns) - {"timestamp"}:
        tol = {"lon": 1e-8, "lat": 1e-8, "ele": 0.0051}.get(c, 1e-9)
        np.testing.assert_allclose(back[c].to_numpy(float), stream[c].to_numpy(float), rtol=0, atol=tol)


def test_write_without_time(stream):
    route = stream.drop(columns="timestamp")
    back = mt.read_stream_bytes(mt.write_stream_text(route, format="kml").encode(), name="x.kml")
    assert list(back.columns) == ["lon", "lat", "ele", "segment"] and len(back) == 60
    with pytest.raises(ValueError, match="TCX needs a time"):
        mt.write_stream_text(route, format="tcx")
    with pytest.raises(ValueError, match="GPX, TCX and KML"):
        mt.write_stream_text(stream, format="fit")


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

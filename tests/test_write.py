"""write_stream() against the files that R writes, and its round trip.

tests/readers/written.* are made by make_expected.R (same folder).
"""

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

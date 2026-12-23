"""read_stream() on every format, and summarise_stream(), against the R package.

tests/readers/*.json are made by make_expected.R (same folder).
"""

import json
import os

import numpy as np
import pandas as pd
import pytest

import metrictrails as mt

HERE = os.path.join(os.path.dirname(__file__), "readers")
EXPECTED = json.load(open(os.path.join(HERE, "expected.json")))


@pytest.mark.filterwarnings("ignore:.*damaged or truncated")
@pytest.mark.parametrize("file", sorted(EXPECTED))
def test_reader(file):
    want = EXPECTED[file]
    own = os.path.join(HERE, file)
    s = mt.read_stream(own if os.path.exists(own) else mt.extdata(file))
    assert list(s.columns) == list(want)
    for column, w in want.items():
        v = s[column]
        if column == "timestamp":
            v = (pd.to_datetime(v, utc=True) - pd.Timestamp(0, tz="UTC")).dt.total_seconds()
        v = np.asarray(v, dtype=float)
        got = {"n": len(v), "missing": int(np.isnan(v).sum()), "first": v[0], "last": v[-1],
               "sum": np.nansum(v - v[~np.isnan(v)][0])}
        for k, x in w.items():
            if x is None:
                assert np.isnan(got[k]), (column, k)
            else:
                assert got[k] == pytest.approx(x, abs=1e-6, rel=1e-9), (column, k)


SUMMARIES = json.load(open(os.path.join(HERE, "expected_summary.json")))


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("file", sorted(SUMMARIES))
def test_summary(file):
    own = os.path.join(HERE, file)
    s = mt.uniform_stream(mt.read_stream(own if os.path.exists(own) else mt.extdata(file)))
    n = len(s)
    got = {"whole": mt.summarise_stream(s), "half": mt.summarise_stream(s.iloc[:(n + 1) // 2]),
           "parts": mt.summarise_stream(s.assign(segment=np.arange(n) // max(2, n // 3))),
           "arguments": mt.summarise_stream(s, window=30, closed_tol=0),
           "short": mt.summarise_stream(s.iloc[:2])}
    for name, want in SUMMARIES[file].items():
        assert list(got[name].columns) == list(want), name
        for k, w in want.items():
            g = float(got[name][k].iloc[0])
            if w is None:
                assert np.isnan(g), (name, k)
            else:
                assert g == pytest.approx(w, abs=1e-6, rel=1e-9), (name, k)


def test_errors():
    with pytest.raises(ValueError, match="GPX, TCX, KML, KMZ and FIT"):
        mt.read_stream_bytes(b"", name="a.csv")
    with pytest.raises(ValueError, match="not a valid FIT"):
        mt.read_stream_bytes(b"text, not FIT", name="a.fit")
    with pytest.raises(ValueError, match="No track points"):
        mt.read_stream(mt.extdata("kml_route.kml"), type="track")

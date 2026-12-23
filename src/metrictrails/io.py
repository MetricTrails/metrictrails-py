"""Reading and writing streams (port of R/read_stream.R and R/write_stream.R).

Reads GPX, TCX, KML, KMZ and FIT; writes GPX.

The R package reads GPX through GDAL (sf::st_read). This port parses the GPX
text directly, reproducing what the GDAL GPX driver returns for track and
route points: coordinates, `ele`, `time`, and one segment per track segment
(or per route). Point extensions are parsed with the same regular
expressions as the R code.
"""

import io
import math
import os
import re
import warnings
import zipfile
from datetime import datetime, timezone

import numpy as np
import pandas as pd

from ._utils import check_columns, segment_id, seconds_to_datetime

_ATTR = re.compile(r"""([A-Za-z_:][A-Za-z0-9_.:-]*)\s*=\s*("([^"]*)"|'([^']*)')""")
_RESERVED = {"lon", "lat", "ele", "timestamp", "time", "segment", "lng", "longitude",
             "latitude", "elevation", "altitude", "alt", "datetime"}


def _strip_comments(text):
    return re.sub(r"(?s)<!--.*?-->", "", text)


def _local(tag):
    return tag.split(":")[-1]


def _attrs(start_tag):
    out = {}
    for m in _ATTR.finditer(start_tag):
        out[_local(m.group(1))] = m.group(3) if m.group(3) is not None else m.group(4)
    return out


def _child_text(block, name):
    m = re.search(r"(?s)<(?:[A-Za-z0-9_]+:)?" + name + r"(?:\s[^>]*)?>(.*?)</(?:[A-Za-z0-9_]+:)?"
                  + name + r"\s*>", block)
    if m is None:
        return None
    return m.group(1).strip()


def _parse_time(text):
    """ISO 8601 date-time to seconds since the epoch (UTC); None if invalid."""
    if text is None or text == "":
        return None
    m = re.match(r"^(\d{4})-(\d{2})-(\d{2})[T ](\d{2}):(\d{2}):(\d{2})(\.\d+)?"
                 r"(Z|[+-]\d{2}:?\d{2})?$", text.strip())
    if m is None:
        return None
    y, mo, d, h, mi, s = (int(m.group(i)) for i in range(1, 7))
    frac = float(m.group(7)) if m.group(7) else 0.0
    secs = datetime(y, mo, d, h, mi, s, tzinfo=timezone.utc).timestamp() + frac
    tz = m.group(8)
    if tz and tz != "Z":
        sign = 1 if tz[0] == "+" else -1
        digits = tz[1:].replace(":", "")
        secs -= sign * (int(digits[:2]) * 3600 + int(digits[2:]) * 60)
    return secs


def _points(text, container, seg_tag, point_tag):
    """Points of every <container> (trk or rte), with their segment key."""
    rows = []
    cont_re = re.compile(r"(?s)<(?:[A-Za-z0-9_]+:)?" + container + r"[\s>].*?</(?:[A-Za-z0-9_]+:)?"
                         + container + r"\s*>")
    pt_re = re.compile(r"(?s)<(?:[A-Za-z0-9_]+:)?" + point_tag + r"(\s[^>]*?)?(/>|>(.*?)</(?:[A-Za-z0-9_]+:)?"
                       + point_tag + r"\s*>)")
    for fid, cm in enumerate(cont_re.finditer(text)):
        block = cm.group(0)
        if seg_tag is None:
            groups = [block]
        else:
            seg_re = re.compile(r"(?s)<(?:[A-Za-z0-9_]+:)?" + seg_tag + r"[\s>].*?</(?:[A-Za-z0-9_]+:)?"
                                + seg_tag + r"\s*>")
            groups = [m.group(0) for m in seg_re.finditer(block)]
        for sid, g in enumerate(groups):
            for pm in pt_re.finditer(g):
                attrs = _attrs(pm.group(1) or "")
                inner = pm.group(3) or ""
                # nested <extensions> may contain tags called ele or time
                core = re.sub(r"(?s)<extensions>.*?</extensions>", "", inner)
                ele = _child_text(core, "ele")
                tim = _child_text(core, "time")
                rows.append((float(attrs.get("lon", "nan")), float(attrs.get("lat", "nan")),
                             _num(ele), _parse_time(tim), f"{fid} {sid}"))
    return rows


def _num(s):
    if s is None:
        return np.nan
    try:
        return float(s)
    except ValueError:
        return np.nan


def _check_type(type):
    if type not in ("auto", "track", "route"):
        raise ValueError("'type' must be one of 'auto', 'track', 'route'")


def read_stream(file, type="auto"):
    """Read a GNSS stream from a GPX, TCX, KML, KMZ or FIT file.

    Returns a DataFrame with `lon`, `lat` and, when available, `ele`,
    `timestamp` (UTC), `segment` and sensor variables (`hr`, `cad`, `atemp`,
    `power`, `speed`, `distance`; GPX keeps its original extension names).
    """
    _check_type(type)
    if not os.path.exists(file):
        raise FileNotFoundError(f"File not found: {file}")
    with open(file, "rb") as fh:
        return read_stream_bytes(fh.read(), type=type, name=os.path.basename(file))


def read_stream_bytes(content, type="auto", name="input"):
    """read_stream() on the content of a file; the format is the extension of `name`."""
    _check_type(type)

    def text():
        return content.decode("utf-8", errors="replace")

    fmt = re.sub(r"(?s)^.*\.", "", name).lower()
    if fmt == "gpx":
        return read_stream_text(text(), type=type, name=name)
    if fmt == "tcx":
        return _finish_stream(_tcx_points(_strip_comments(text())), type, name)
    if fmt == "kml":
        return _finish_stream(_kml_points(_strip_comments(text())), type, name)
    if fmt == "kmz":
        return _finish_stream(_kml_points(_strip_comments(_kmz_text(content, name))), type, name)
    if fmt == "fit":
        return _finish_stream(_fit_points(content, name), type, name)
    raise ValueError("read_stream() reads GPX, TCX, KML, KMZ and FIT files.")


def read_stream_text(raw, type="auto", name="input"):
    """read_stream() on the text of a GPX file."""
    text = "\n".join(raw.splitlines())
    clean = _strip_comments(text)
    track = _points(clean, "trk", "trkseg", "trkpt")
    route = _points(clean, "rte", None, "rtept")
    if type == "auto":
        layer = "track" if len(track) > 0 else "route"
    else:
        layer = type
    rows = track if layer == "track" else route
    if len(rows) == 0:
        raise ValueError(f"No {layer} points found in {name} (waypoint-only files are not streams).")

    lon = np.array([r[0] for r in rows], dtype=float)
    lat = np.array([r[1] for r in rows], dtype=float)
    ele = np.array([r[2] for r in rows], dtype=float)
    tim = [r[3] for r in rows]
    stream = pd.DataFrame({"lon": lon, "lat": lat})
    if np.any(~np.isnan(ele)):
        stream["ele"] = ele
    if any(t is not None for t in tim):
        secs = np.array([np.nan if t is None else t for t in tim], dtype=float)
        stream["timestamp"] = seconds_to_datetime(secs).to_numpy()
    keys = [r[4] for r in rows]
    codes, _ = pd.factorize(pd.Series(keys), sort=False)
    stream["segment"] = codes.astype(int) + 1

    if "<extensions>" in text:
        tag = "trkpt" if layer == "track" else "rtept"
        blocks = re.findall(r"(?s)<" + tag + r"[ >].*?(?:</" + tag + r">|/>)", text)
        if len(blocks) == len(stream):
            ext = []
            for b in blocks:
                if "<extensions>" in b:
                    ext.append(re.sub(r"(?s)^.*?<extensions>(.*)</extensions>.*$", r"\1", b, count=1))
                else:
                    ext.append("")
            leaf_re = re.compile(r"<([A-Za-z0-9_]+:)?[A-Za-z0-9_]+>[^<]*</")
            names = []
            for e in ext:
                for m in leaf_re.finditer(e):
                    leaf = re.sub(r"^<([A-Za-z0-9_]+:)?([A-Za-z0-9_]+)>.*$", r"\2", m.group(0),
                                  flags=re.DOTALL)
                    if leaf not in names:
                        names.append(leaf)
            for leaf in names:
                pattern = re.compile(r"<([A-Za-z0-9_]+:)?" + leaf + r">([^<]*)</")
                value = np.full(len(ext), np.nan)
                for i, e in enumerate(ext):
                    m = pattern.search(e)
                    if m is not None:
                        value[i] = _num(m.group(2).strip())
                col = leaf
                if col.lower() in _RESERVED or col in stream.columns:
                    col = "ext_" + leaf
                if np.any(~np.isnan(value)) and col not in stream.columns:
                    stream[col] = value
        else:
            warnings.warn("Point extensions could not be aligned with the points and were skipped.")
    return stream


# ---- Shared by the other formats ----------------------------------------------

# Every reader returns a list of points with `layer` ("track" or "route"),
# `key` (one value per segment) and these values; NaN is missing.
_SENSORS = ["hr", "cad", "atemp", "power", "speed", "distance"]


def _finish_stream(points, type, name):
    """From the points of a file to the stream of read_stream()."""
    points = [p for p in points if not math.isnan(p["lon"]) and not math.isnan(p["lat"])]
    if type != "auto":
        layer = type
    else:
        layer = "track" if any(p["layer"] == "track" for p in points) else "route"
    points = [p for p in points if p["layer"] == layer]
    if len(points) == 0:
        raise ValueError(f"No {layer} points found in {name} (waypoint-only files are not streams).")

    def col(c):
        return np.array([p.get(c, np.nan) for p in points], dtype=float)

    stream = pd.DataFrame({"lon": col("lon"), "lat": col("lat")})
    ele = col("ele")
    if np.any(~np.isnan(ele)):
        stream["ele"] = ele
    secs = col("timestamp")
    if np.any(~np.isnan(secs)):
        stream["timestamp"] = seconds_to_datetime(secs).to_numpy()
    codes, _ = pd.factorize(pd.Series([p["key"] for p in points]), sort=False)
    stream["segment"] = codes.astype(int) + 1
    for c in _SENSORS:
        value = col(c)
        if np.any(~np.isnan(value)):
            stream[c] = value
    return stream


def _iso_seconds(text):
    secs = _parse_time(text)
    return np.nan if secs is None else secs


def _xml_tags(text, names):
    """Opening tags with the given names: (name, start, end) of each one."""
    pattern = r"<(?:[A-Za-z0-9_]+:)?(" + "|".join(names) + r")(?=[\s/>])[^>]*>"
    return [(m.group(1), m.start(), m.end()) for m in re.finditer(pattern, text)]


def _xml_value(block, name):
    """Text of the first <name> of a block; None when it is not there."""
    m = re.search(r"<(?:[A-Za-z0-9_]+:)?" + name + r"(?:\s[^>]*)?>\s*([^<]*)</", block)
    return None if m is None else m.group(1)


# ---- TCX ----------------------------------------------------------------------

def _tcx_points(text):
    tags = _xml_tags(text, ["Activity", "Course", "Lap", "Track", "Trackpoint"])
    # a Track starts a segment, unless it is the first one of a lap that follows
    # another lap: laps are marks on a continuous recording, not gaps
    layer = None
    key = 0
    new_part = new_lap = False
    points = []
    for i, (name, start, _) in enumerate(tags):
        if name in ("Activity", "Course"):
            layer = "track" if name == "Activity" else "route"
            new_part, new_lap = True, False
        elif name == "Lap":
            new_lap = True
        elif name == "Track":
            if new_part or not new_lap:
                key += 1
            new_part = new_lap = False
        elif layer is not None:
            block = text[start:tags[i + 1][1] if i + 1 < len(tags) else len(text)]
            block = re.sub(r"(?s)</(?:[A-Za-z0-9_]+:)?Trackpoint\s*>.*$", "", block)
            heart = re.search(r"<(?:[A-Za-z0-9_]+:)?HeartRateBpm", block)
            cadence = _num(_xml_value(block, "Cadence"))
            points.append({
                "layer": layer, "key": key,
                "lon": _num(_xml_value(block, "LongitudeDegrees")),
                "lat": _num(_xml_value(block, "LatitudeDegrees")),
                "ele": _num(_xml_value(block, "AltitudeMeters")),
                "timestamp": _iso_seconds(_xml_value(block, "Time")),
                "hr": np.nan if heart is None else _num(_xml_value(block[heart.start():], "Value")),
                "cad": _num(_xml_value(block, "RunCadence")) if math.isnan(cadence) else cadence,
                "power": _num(_xml_value(block, "Watts")),
                "speed": _num(_xml_value(block, "Speed")),
                "distance": _num(_xml_value(block, "DistanceMeters"))})
    return points


# ---- KML and KMZ --------------------------------------------------------------

def _kmz_text(content, name):
    """The first KML document of a zip file."""
    with zipfile.ZipFile(io.BytesIO(content)) as z:
        inside = [n for n in z.namelist() if n.lower().endswith(".kml")]
        if len(inside) == 0:
            raise ValueError(f"No KML document found in {name}.")
        return z.read(inside[0]).decode("utf-8", errors="replace")


def _kml_points(text):
    text = re.sub(r"(?s)<!\[CDATA\[.*?\]\]>", "", text)
    tags = _xml_tags(text, ["Track", "when", "coord", "LineString", "LinearRing", "Point", "coordinates"])
    shapes = []
    for i, (name, _, end) in enumerate(tags):
        if name in ("Track", "LineString", "LinearRing", "Point"):
            shapes.append({"name": name, "when": [], "coord": [], "coordinates": []})
        elif shapes:
            # text of the tag, up to the next one
            value = text[end:tags[i + 1][1] if i + 1 < len(tags) else len(text)]
            shapes[-1][name].append(re.sub(r"(?s)<.*$", "", value).strip())
    points = []
    for key, shape in enumerate(shapes):
        time = None
        if shape["name"] == "Track":
            layer = "track"
            xyz = [v.split() for v in shape["coord"]]
            if len(shape["when"]) == len(xyz):
                time = [_iso_seconds(v) for v in shape["when"]]
        elif shape["name"] == "LineString":
            layer = "route"
            xyz = [v.split(",") for c in shape["coordinates"] for v in c.split()]
        else:
            continue
        for i, v in enumerate(xyz):
            x, y, z = (_num(v[k]) if len(v) > k else np.nan for k in range(3))
            points.append({"layer": layer, "key": key, "lon": x, "lat": y, "ele": z,
                           "timestamp": np.nan if time is None else time[i]})
    return points


# ---- FIT ----------------------------------------------------------------------

# size, sign and invalid value of the FIT base types that hold one number
_FIT_TYPES = {0: (1, False, 255), 1: (1, True, 127), 2: (1, False, 255), 3: (2, True, 32767),
              4: (2, False, 65535), 5: (4, True, 2147483647), 6: (4, False, 4294967295),
              10: (1, False, 0), 11: (2, False, 0), 12: (4, False, 0)}

_FIT_EPOCH = 631065600  # 1989-12-31T00:00:00Z


def _fit_field(content, at, definition, field):
    """One field of the message at `at`; NaN when it is absent or invalid."""
    f = definition["fields"].get(field)
    if f is None:
        return np.nan
    size, base, offset = f
    known = _FIT_TYPES.get(base & 31)
    if known is None or known[0] != size:
        return np.nan
    value = int.from_bytes(content[at + offset:at + offset + size], definition["order"], signed=known[1])
    return np.nan if value == known[2] else float(value)


def _fit_points(content, name):
    def is_header(at):
        return at + 12 <= len(content) and content[at] >= 12 and content[at + 8:at + 12] == b".FIT"

    if not is_header(0):
        raise ValueError(f"{name} is not a valid FIT file.")
    points = []
    damaged = False
    start = key = 0
    while is_header(start):
        key += 1
        first = start + content[start]
        end = first + int.from_bytes(content[start + 4:start + 8], "little")
        records, course, broken = _fit_messages(content, first, min(end, len(content)))
        damaged = damaged or broken or end > len(content)
        for at, definition, time in records:
            def value(field, scale=1, offset=0):
                return _fit_field(content, at, definition, field) / scale - offset

            def either(a, b):
                return b if math.isnan(a) else a

            secs = either(time, value(253))
            if secs < 268435456:  # seconds since power-up, not a date
                secs = np.nan
            points.append({
                "layer": "route" if course else "track", "key": key,
                "lon": value(1) * 180 / 2147483648, "lat": value(0) * 180 / 2147483648,
                "ele": either(value(78, 5, 500), value(2, 5, 500)), "timestamp": secs + _FIT_EPOCH,
                "hr": value(3), "cad": value(4), "atemp": value(13), "power": value(7),
                "speed": either(value(73, 1000), value(6, 1000)), "distance": value(5, 100)})
        start = end + 2  # two bytes of checksum
    if damaged:
        warnings.warn(f"{name} is damaged or truncated; the readings before that point are kept.")
    return points


def _fit_messages(content, first, end):
    """Walks the messages of a FIT file.

    Returns the position and definition of every record message, with its time
    when the header carries a compressed one, whether the file is a course, and
    whether it is damaged.
    """
    current = [None] * 16  # definition in use by local message type
    records = []
    course = False
    clock = np.nan  # last timestamp, base of the compressed ones
    i = first
    while i < end:
        header = content[i]
        compressed = header >= 128
        if not compressed and header & 64:
            # definition message
            if i + 5 >= end:
                return records, course, True
            order = "big" if content[i + 2] == 1 else "little"
            n_fields = content[i + 5]
            following = i + 6 + 3 * n_fields
            n_developer = 0
            if header & 32:
                if following >= end:
                    return records, course, True
                n_developer = content[following]
                following += 1 + 3 * n_developer
            if following > end:
                return records, course, True
            fields = {}
            length = 0
            for k in range(n_fields):
                number, size, base = content[i + 6 + 3 * k:i + 9 + 3 * k]
                fields.setdefault(number, (size, base, length))
                length += size
            for k in range(n_developer):
                length += content[i + 7 + 3 * n_fields + 3 * k + 1]
            current[header & 15] = {"global": int.from_bytes(content[i + 3:i + 5], order),
                                    "order": order, "fields": fields, "length": length}
            i = following
            continue
        definition = current[(header & 96) // 32 if compressed else header & 15]
        at = i + 1
        if definition is None or at + definition["length"] > end:
            return records, course, True
        time = np.nan
        if compressed:
            if not math.isnan(clock):
                clock += ((header & 31) - clock % 32) % 32
                time = clock
        elif 253 in definition["fields"]:
            value = _fit_field(content, at, definition, 253)
            if not math.isnan(value):
                clock = value
        if definition["global"] == 0:
            course = course or _fit_field(content, at, definition, 0) == 6
        elif definition["global"] == 20:
            records.append((at, definition, time))
        i = at + definition["length"]
    return records, course, False


# ---- Writing GPX --------------------------------------------------------------

def _fmt_fixed(x, digits):
    return "%.*f" % (digits, x)


def write_stream(data, file, name=None):
    """Write a stream as a GPX 1.1 track; returns `file`."""
    check_columns(data, ["lon", "lat"], "write_stream")
    text = write_stream_text(data, name=name)
    with open(file, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    return file


def write_stream_text(data, name=None):
    """GPX text that write_stream() would write."""
    check_columns(data, ["lon", "lat"], "write_stream")
    seg = segment_id(data)
    lat = np.asarray(data["lat"], dtype=float)
    lon = np.asarray(data["lon"], dtype=float)
    has_ele = "ele" in data.columns
    has_time = "timestamp" in data.columns
    if has_ele:
        ele = np.asarray(data["ele"], dtype=float)
    if has_time:
        ts = pd.to_datetime(data["timestamp"], utc=True)
    pts = []
    for i in range(len(data)):
        p = '<trkpt lat="' + _fmt_fixed(lat[i], 8) + '" lon="' + _fmt_fixed(lon[i], 8) + '">'
        if has_ele and not np.isnan(ele[i]):
            p += "<ele>" + _fmt_fixed(ele[i], 2) + "</ele>"
        if has_time and not pd.isna(ts.iloc[i]):
            p += "<time>" + ts.iloc[i].floor("s").strftime("%Y-%m-%dT%H:%M:%SZ") + "</time>"
        pts.append("      " + p + "</trkpt>")
    out = ['<?xml version="1.0" encoding="UTF-8"?>',
           '<gpx version="1.1" creator="metrictrails" xmlns="http://www.topografix.com/GPX/1/1">',
           "  <trk>"]
    if name is not None:
        out.append("    <name>" + str(name) + "</name>")
    for s in pd.unique(seg):
        out.append("    <trkseg>")
        out.extend(p for p, g in zip(pts, seg) if g == s)
        out.append("    </trkseg>")
    out += ["  </trk>", "</gpx>"]
    return "\n".join(out) + "\n"

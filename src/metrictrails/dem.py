"""Digital Elevation Models (port of R/dem.R).

The R package uses terra (GDAL). Here a DEM is a small `Raster` object
(values, extent, resolution, CRS) so that the arithmetic that matters for the
results (bilinear extraction, refinement and aggregation) is written out in
full and shared with the JavaScript port. GDAL, through rasterio, is only
used to read GeoTIFF files and, in get_dem(), to project the DEM, as terra
does.
"""

import json
import math
import os
import time
import urllib.error
import urllib.request
import warnings
from dataclasses import dataclass

import numpy as np

from . import _rstats as rs
from ._utils import check_columns, segment_id, to_lonlat, to_metric, utm_epsg, _project



@dataclass
class Raster:
    """Single-band raster: `values[row, col]`, row 0 at the top (north)."""

    values: np.ndarray
    xmin: float
    ymax: float
    xres: float
    yres: float
    crs: str

    @property
    def nrow(self):
        return self.values.shape[0]

    @property
    def ncol(self):
        return self.values.shape[1]

    @property
    def xmax(self):
        return self.xmin + self.ncol * self.xres

    @property
    def ymin(self):
        return self.ymax - self.nrow * self.yres

    def is_lonlat(self):
        from pyproj import CRS
        return CRS.from_user_input(self.crs).is_geographic


def read_raster(path):
    """Read the first band of a raster file (needs rasterio)."""
    import rasterio

    with rasterio.open(path) as src:
        v = src.read(1).astype(float)
        if src.nodata is not None and not math.isnan(src.nodata):
            v[v == src.nodata] = np.nan
        t = src.transform
        if t.b != 0 or t.d != 0:
            raise ValueError("Rotated rasters are not supported.")
        crs = src.crs.to_string() if src.crs is not None else ""
        epsg = src.crs.to_epsg() if src.crs is not None else None
        if epsg is not None:
            crs = f"EPSG:{epsg}"
        return Raster(v, t.c, t.f, t.a, -t.e, crs)


def write_raster(dem, path):
    """Write a Raster to GeoTIFF (needs rasterio)."""
    import rasterio
    from rasterio.transform import from_origin

    with rasterio.open(path, "w", driver="GTiff", height=dem.nrow, width=dem.ncol, count=1,
                       dtype="float64", crs=dem.crs, nodata=np.nan,
                       transform=from_origin(dem.xmin, dem.ymax, dem.xres, dem.yres)) as dst:
        dst.write(dem.values, 1)
    return path


def _as_raster(dem):
    if isinstance(dem, Raster):
        return dem
    if isinstance(dem, (str, os.PathLike)):
        return read_raster(dem)
    raise TypeError("'dem' must be a Raster or a path to a raster file.")


# ---- extraction -------------------------------------------------------------------

def extract_simple(dem, x, y):
    """Value of the cell containing every point (terra 'simple')."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    out = np.full(x.size, np.nan)
    col = np.floor((x - dem.xmin) / dem.xres)
    row = np.floor((dem.ymax - y) / dem.yres)
    col = np.where(x == dem.xmax, dem.ncol - 1, col)
    row = np.where(y == dem.ymin, dem.nrow - 1, row)
    ok = (col >= 0) & (col < dem.ncol) & (row >= 0) & (row < dem.nrow)
    out[ok] = dem.values[row[ok].astype(int), col[ok].astype(int)]
    return out


def _lerp(a, b, w):
    out = a + w * (b - a)
    out = np.where(np.isnan(a), b, out)
    out = np.where(np.isnan(b), a, out)
    return out


def extract_bilinear(dem, x, y):
    """Bilinear interpolation between the four nearest cell centres (terra 'bilinear').

    Inside the outer half cell the nearest centres are used (no extrapolation);
    a missing cell is replaced by its neighbour along the interpolation axis.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    out = np.full(x.size, np.nan)
    inside = (x >= dem.xmin) & (x <= dem.xmax) & (y >= dem.ymin) & (y <= dem.ymax)
    if not inside.any():
        return out
    cf = np.clip((x[inside] - dem.xmin) / dem.xres - 0.5, 0, dem.ncol - 1)
    rf = np.clip((dem.ymax - y[inside]) / dem.yres - 0.5, 0, dem.nrow - 1)
    c0 = np.minimum(np.floor(cf).astype(int), max(dem.ncol - 2, 0))
    r0 = np.minimum(np.floor(rf).astype(int), max(dem.nrow - 2, 0))
    c1 = np.minimum(c0 + 1, dem.ncol - 1)
    r1 = np.minimum(r0 + 1, dem.nrow - 1)
    wc = cf - c0
    wr = rf - r0
    v = dem.values
    top = _lerp(v[r0, c0], v[r0, c1], wc)
    bottom = _lerp(v[r1, c0], v[r1, c1], wc)
    out[inside] = _lerp(top, bottom, wr)
    return out


# ---- resampling -------------------------------------------------------------------

def _warp_same_crs(dem, xmin, ymax, res, nrow, ncol, method):
    """GDAL warp (bilinear or nearest) of `dem` to a grid in the same CRS."""
    xs = xmin + (np.arange(ncol) + 0.5) * res
    ys = ymax - (np.arange(nrow) + 0.5) * res
    px = (xs - dem.xmin) / dem.xres  # source pixel coordinates (0 = left edge)
    py = (dem.ymax - ys) / dem.yres
    return _warp_pixels(dem, px[None, :].repeat(nrow, 0), py[:, None].repeat(ncol, 1), method,
                        dem.xres / res, dem.yres / res)


def _warp_pixels(dem, px, py, method, xscale, yscale):
    v = dem.values
    nr, nc = v.shape
    out = np.full(px.shape, np.nan)
    inside = (px >= 0) & (px < nc) & (py >= 0) & (py < nr)
    if method == "near":
        ix = np.floor(px + 1e-10).astype(int)
        iy = np.floor(py + 1e-10).astype(int)
        ok = inside & (ix >= 0) & (ix < nc) & (iy >= 0) & (iy < nr)
        out[ok] = v[iy[ok], ix[ok]]
        return out
    # bilinear; when the destination is coarser the kernel widens (as in GDAL)
    xs = min(xscale, 1.0)
    ys = min(yscale, 1.0)
    rx = 1.0 / xs
    ry = 1.0 / ys
    pxi = px[inside]
    pyi = py[inside]
    acc = np.zeros(pxi.size)
    wsum = np.zeros(pxi.size)
    x0 = np.floor(pxi - 0.5 - rx + 1).astype(int)
    y0 = np.floor(pyi - 0.5 - ry + 1).astype(int)
    nx = int(math.ceil(2 * rx)) + 1
    ny = int(math.ceil(2 * ry)) + 1
    for dy in range(ny):
        iy = y0 + dy
        wy = 1 - np.abs((iy + 0.5 - pyi) * ys)
        for dx in range(nx):
            ix = x0 + dx
            wx = 1 - np.abs((ix + 0.5 - pxi) * xs)
            w = np.where((wx > 0) & (wy > 0), wx * wy, 0.0)
            ok = (w > 0) & (ix >= 0) & (ix < nc) & (iy >= 0) & (iy < nr)
            val = np.full(pxi.size, np.nan)
            val[ok] = v[iy[ok], ix[ok]]
            ok &= ~np.isnan(val)
            acc[ok] += w[ok] * val[ok]
            wsum[ok] += w[ok]
    res = np.full(pxi.size, np.nan)
    good = wsum >= 1e-6
    res[good] = acc[good] / wsum[good]
    out[inside] = res
    return out


def _aggregate(dem, fact, fun):
    nr = math.ceil(dem.nrow / fact)
    nc = math.ceil(dem.ncol / fact)
    out = np.full((nr, nc), np.nan)
    f = {"mean": rs.r_mean, "median": rs.r_median, "min": np.min, "max": np.max}[fun]
    for i in range(nr):
        for j in range(nc):
            block = dem.values[i * fact:(i + 1) * fact, j * fact:(j + 1) * fact].ravel()
            block = block[~np.isnan(block)]
            if block.size:
                out[i, j] = f(block)
    return Raster(out, dem.xmin, dem.ymax, dem.xres * fact, dem.yres * fact, dem.crs)


def resample_dem(dem, res, method="bilinear"):
    """Refine (bilinear, near) or coarsen (mean, median, min, max) a DEM in a metric CRS."""
    if method not in ("bilinear", "near", "mean", "median", "min", "max"):
        raise ValueError("'method' must be one of bilinear, near, mean, median, min, max")
    dem = _as_raster(dem)
    if dem.is_lonlat():
        raise ValueError("The DEM must be in a metric CRS; project it first.")
    if method in ("bilinear", "near"):
        nc = math.ceil((dem.xmax - dem.xmin) / res)
        nr = math.ceil((dem.ymax - dem.ymin) / res)
        values = _warp_same_crs(dem, dem.xmin, dem.ymax, res, nr, nc, method)
        return Raster(values, dem.xmin, dem.ymax, float(res), float(res), dem.crs)
    fact = round(res / dem.xres)
    if fact < 2:
        raise ValueError("Aggregation needs 'res' to be at least twice the current resolution "
                         f"({float(f'{dem.xres:.3g}'):g} m).")
    return _aggregate(dem, int(fact), method)


# ---- Copernicus DEM ------------------------------------------------------------------

def _gaussian_dem(dem, rows, cols):
    """Gaussian mean of every cell and its neighbours, up to 3 standard deviations
    (`rows`, `cols`: in cells). Missing cells have no weight and stay missing."""
    def along(m, s):
        r = math.ceil(3 * s)
        w = np.exp(-np.arange(-r, r + 1) ** 2 / (2 * s ** 2))
        n = m.shape[0]
        pad = np.vstack([np.zeros((r, m.shape[1])), m, np.zeros((r, m.shape[1]))])
        return sum(w[k] * pad[k:k + n] for k in range(2 * r + 1))

    def both(m):
        return along(along(m, rows).T, cols).T

    ok = ~np.isnan(dem)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = both(np.where(ok, dem, 0.0)) / both(ok.astype(float))
    out[~ok] = np.nan
    return out


def _copernicus_dem(data, buffer=500, max_tiles=math.inf, smooth=30, read=None):
    """The Copernicus DEM GLO-30 around a stream, smoothed, on its own grid (EPSG:4326).

    The files hold 1 by 1 degree: 3600 rows and, by latitude, 3600 to 360 columns;
    the centre of their first cell is their north-west corner. Where a stream crosses
    files of different width, all take the finest one.
    """
    read = read or _read_copernicus
    lon = np.asarray(data["lon"], dtype=float)
    lat = np.asarray(data["lat"], dtype=float)
    ok = ~np.isnan(lon) & ~np.isnan(lat)
    lon, lat = lon[ok], lat[ok]
    margin = buffer + 3 * smooth + 70  # 70 m: the two cells of the interpolation
    dlat = margin / 110574
    dlon = margin / (111320 * math.cos(min(np.abs(lat).max() + dlat, 89) * math.pi / 180))
    tiles = {(int(s), int(w)) for dy in (-1, 0, 1) for dx in (-1, 0, 1)
             for s, w in zip(np.ceil(lat + dy * dlat) - 1, np.floor(lon + dx * dlon))}
    if len(tiles) > max_tiles:
        raise ValueError(f"{len(tiles)} tiles needed, more than 'max_tiles'.")

    # the part of every file under the stream
    parts = []
    for south, west in sorted(tiles, key=lambda t: (-t[0], t[1])):
        near = (lat + dlat > south) & (lat - dlat <= south + 1) & (lon + dlon >= west) & (lon - dlon < west + 1)
        if not near.any():
            continue
        rows = (max(math.floor((south + 1 - lat[near].max() - dlat) * 3600), 0),
                min(math.ceil((south + 1 - lat[near].min() + dlat) * 3600), 3599))
        cols = (max(lon[near].min() - dlon - west, 0), min(lon[near].max() + dlon - west, 1))
        part = read(south, west, rows, cols)
        if part is not None:
            parts.append((south, west, rows[0], *part))
    n = max((p[4] for p in parts), default=3600)
    r0 = math.floor((90 - lat.max() - dlat) * 3600)
    r1 = math.ceil((90 - lat.min() + dlat) * 3600)
    c0 = math.floor((lon.min() - dlon) * n)
    c1 = math.ceil((lon.max() + dlon) * n)
    dem = np.full((r1 - r0 + 1, c1 - c0 + 1), np.nan)
    for south, west, row0, values, width, col0 in parts:
        values = np.asarray(values, dtype=float)
        rows = (89 - south) * 3600 + row0 + np.arange(values.shape[0])
        cols = np.arange(max(c0, west * n), min(c1, west * n + n - 1) + 1)
        x = (cols - west * n) * width / n - col0
        keep = (x >= 0) & (x <= values.shape[1] - 1)
        cols, x = cols[keep], x[keep]
        j = np.floor(x).astype(int)
        f = x - j
        v = (1 - f) * values[:, j] + f * values[:, np.minimum(j + 1, values.shape[1] - 1)]
        inside = (rows >= r0) & (rows <= r1)
        dem[np.ix_(rows[inside] - r0, cols - c0)] = v[inside]
    if smooth > 0:
        phi = (math.floor((lat.max() + lat.min()) * 2) + 0.5) / 4 * math.pi / 180  # of the quarter of a degree: the same for any stream there
        dem = _gaussian_dem(
            dem, smooth / ((111132.92 - 559.82 * math.cos(2 * phi) + 1.175 * math.cos(4 * phi)) / 3600),
            smooth / ((111412.84 * math.cos(phi) - 93.5 * math.cos(3 * phi)) / n))
    return Raster(dem, (c0 - 0.5) / n, 90 - (r0 - 0.5) / 3600, 1 / n, 1 / 3600, "EPSG:4326")


def _read_copernicus(south, west, rows, cols):
    """Rows `rows` (from 0) and the fraction `cols` of the columns of a file, from the
    Microsoft Planetary Computer: (values, width, col0), or None for a file that does
    not exist (sea)."""
    import rasterio
    from rasterio.windows import Window

    west = (west + 180) % 360 - 180
    name = (f"Copernicus_DSM_COG_10_{'S' if south < 0 else 'N'}{abs(south):02d}_00_"
            f"{'W' if west < 0 else 'E'}{abs(west):03d}_00_DEM")
    error = None
    for _ in range(3):
        try:
            url = f"https://elevationeuwest.blob.core.windows.net/copernicus-dem/COP30_hh/{name}.tif?{_copernicus_token()}"
            try:
                urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60).close()
            except urllib.error.HTTPError as e:
                if e.code == 404:
                    return None
                raise
            with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR"), rasterio.open(f"/vsicurl/{url}") as src:
                col0 = min(math.floor(cols[0] * src.width), src.width - 1)
                col1 = min(math.ceil(cols[1] * src.width), src.width - 1)
                return src.read(1, window=Window(col0, rows[0], col1 - col0 + 1, rows[1] - rows[0] + 1)), src.width, col0
        except Exception as e:
            error = e
    raise RuntimeError(f"Could not read the Copernicus DEM ({name}): {error}")


_pass = {"token": None, "time": 0.0}


def _copernicus_token():
    """The anonymous pass of the Planetary Computer, good for some 45 minutes."""
    if _pass["token"] is None or time.time() - _pass["time"] > 30 * 60:
        with urllib.request.urlopen("https://planetarycomputer.microsoft.com/api/sas/v1/token/cop-dem-glo-30", timeout=60) as r:
            _pass.update(token=json.load(r)["token"], time=time.time())
    return _pass["token"]


def _extract_1m(dem, lon, lat, extract):
    """Elevation at lon/lat from the standard grid, cells of 1 m in UTM with their edges on
    whole metres, refined from `dem` (EPSG:4326). Only the cells used are computed."""
    epsg = utm_epsg(lon, lat)
    px, py = to_metric(lon, lat, epsg).T

    def cell(x, y):
        return extract_bilinear(dem, *to_lonlat(x, y, epsg).T)

    if extract == "simple":
        return cell(np.floor(px) + 0.5, np.floor(py) + 0.5)
    x, y = np.floor(px - 0.5) + 0.5, np.floor(py - 0.5) + 0.5
    f, g = px - x, py - y
    return ((1 - f) * cell(x, y) + f * cell(x + 1, y)) * (1 - g) + ((1 - f) * cell(x, y + 1) + f * cell(x + 1, y + 1)) * g


def _slope_dem(dem, lon, lat):
    """Slope of the ground (rise over run) to the east and to the north, over two cells."""
    dx, dy = dem.xres, dem.yres
    east = extract_bilinear(dem, lon + dx, lat) - extract_bilinear(dem, lon - dx, lat)
    north = extract_bilinear(dem, lon, lat + dy) - extract_bilinear(dem, lon, lat - dy)
    return np.stack([east / (2 * dx * 111320 * np.cos(lat * math.pi / 180)), north / (2 * dy * 111132)], axis=1)


def _fit_track(lon, lat, ele, slope, segment, pos_error):
    """Elevation fitted along the track: the smoothest profile that agrees with the DEM within its error.

    That error is 0.3 m on the flat, and grows with the slope across the track, where a few metres aside
    (`pos_error`) is another elevation. Climbing straight up, the slope across is zero and the DEM is
    followed closely.
    """
    out = ele.copy()
    kx = 111320 * np.cos(lat * math.pi / 180)
    for g in np.unique(segment):
        rows = np.flatnonzero((segment == g) & ~np.isnan(lon) & ~np.isnan(lat))
        n = len(rows)
        if n < 4:
            continue
        dx = np.diff(lon[rows]) * kx[rows[1:]]
        dy = np.diff(lat[rows]) * 111132
        s = np.concatenate([[0], np.cumsum(np.sqrt(dx ** 2 + dy ** 2))])

        # the slope across the track, from its direction over the 15 m before and after
        # (apart, so that turning back does not cancel them)
        across, chord = np.zeros(n), np.zeros(n)
        for side in (np.maximum(np.searchsorted(s, s - 15, side="right") - 1, 0),
                     np.minimum(np.searchsorted(s, s + 15, side="left"), n - 1)):
            dx = (lon[rows[side]] - lon[rows]) * kx[rows]
            dy = (lat[rows[side]] - lat[rows]) * 111132
            across += np.abs(dx * slope[rows, 1] - dy * slope[rows, 0])
            chord += np.sqrt(dx ** 2 + dy ** 2)
        across = np.where(chord < 1, np.hypot(slope[rows, 0], slope[rows, 1]), across / np.maximum(chord, 1))
        across = np.nan_to_num(across)

        # readings closer than half a metre are one knot
        first, knot = [0], np.zeros(n, dtype=int)
        for i in range(n):
            if s[i] - s[first[-1]] >= 0.5:
                first.append(i)
            knot[i] = len(first) - 1
        ok = ~np.isnan(ele[rows])
        if ok[first].sum() < 4:
            continue
        h = np.diff(s[first])
        width = np.minimum((np.concatenate([h[:1], h]) + np.concatenate([h, h[-1:]])) / 2, 30)
        w = np.where(ok[first], width / 10 / ((across[first] * pos_error) ** 2 + 0.3 ** 2), 0)
        z = _smooth_profile(np.where(ok, ele[rows], 0)[first], w, h, 3000)
        out[rows] = np.where(ok, z[knot], np.nan)
    return out


def _smooth_profile(y, w, h, lam):
    """The profile that minimises sum(w * (z - y)^2) + lam * (integral of the squared second
    derivative), at knots `h` metres apart: a system of five diagonals."""
    n = len(y)
    p, q = 1 / h[:-1], 1 / h[1:]
    m = -(p + q)
    c = lam * 2 / (h[:-1] + h[1:])
    a, b, d = np.array(w, dtype=float), np.zeros(n), np.zeros(n)  # the diagonal, and the two above it
    a[:-2] += c * p * p
    a[1:-1] += c * m * m
    a[2:] += c * q * q
    b[:-2] += c * p * m
    b[1:-1] += c * m * q
    d[:-2] += c * p * q
    a, b, d, z = a.tolist(), b.tolist(), d.tolist(), (w * y).tolist()
    for i in range(n):  # LDL' factors, in place
        if i > 0:
            a[i] -= b[i - 1] ** 2 * a[i - 1]
            z[i] -= b[i - 1] * z[i - 1]
            b[i] -= b[i - 1] * d[i - 1] * a[i - 1]
        if i > 1:
            a[i] -= d[i - 2] ** 2 * a[i - 2]
            z[i] -= d[i - 2] * z[i - 2]
        b[i] /= a[i]
        d[i] /= a[i]
    for i in range(n):
        z[i] /= a[i]
    for i in range(n - 2, -1, -1):
        z[i] -= b[i] * z[i + 1] + (d[i] * z[i + 2] if i < n - 2 else 0)
    return np.array(z)


def get_dem(data, z=None, res=1, method="bilinear", buffer=500, max_tiles=math.inf, smooth=30):
    """Read the Copernicus DEM GLO-30 around the stream and refine it to cells of `res` metres in its UTM zone.

    The standard is 1 m, with the edges of the cells on whole metres; None keeps about the original cells.
    `smooth` is the standard deviation (m) of a Gaussian mean of the cells, 0 for none; `z` is ignored (deprecated).
    Needs rasterio. Returns a `Raster`.
    """
    from rasterio.transform import from_origin
    from rasterio.warp import Resampling, calculate_default_transform, reproject

    check_columns(data, ["lon", "lat"], "get_dem")
    if z is not None:
        warnings.warn("'z' is ignored: the DEM is no longer read from the Terrain Tiles.")
    epsg = utm_epsg(data["lon"], data["lat"])
    src = _copernicus_dem(data, buffer, max_tiles, smooth)
    xy = to_metric(data["lon"], data["lat"], epsg)
    box = np.array([np.nanmin(xy[:, 0]) - buffer, np.nanmin(xy[:, 1]) - buffer, np.nanmax(xy[:, 0]) + buffer, np.nanmax(xy[:, 1]) + buffer])
    grid = res is not None and method in ("bilinear", "near")
    if grid:
        box = np.concatenate([np.floor(box[:2] / res), np.ceil(box[2:] / res)]) * res
        dst_t = from_origin(box[0], box[3], res, res)
        dw, dh = round((box[2] - box[0]) / res), round((box[3] - box[1]) / res)
    else:
        dst_t, dw, dh = calculate_default_transform(src.crs, f"EPSG:{epsg}", src.ncol, src.nrow, src.xmin, src.ymin, src.xmax, src.ymax)
    dst = np.full((dh, dw), np.nan)
    reproject(src.values, dst, src_transform=from_origin(src.xmin, src.ymax, src.xres, src.yres), src_crs=src.crs,
              dst_transform=dst_t, dst_crs=f"EPSG:{epsg}", resampling=Resampling.nearest if method == "near" else Resampling.bilinear, src_nodata=np.nan, dst_nodata=np.nan)
    dem = Raster(dst, dst_t.c, dst_t.f, dst_t.a, -dst_t.e, f"EPSG:{epsg}")
    if grid:
        return dem
    dem = crop(dem, box)
    if res is not None:
        dem = resample_dem(dem, res, method=method)
    return dem


def crop(dem, box):
    """terra::crop to (xmin, ymin, xmax, ymax), snapped outwards to the cell grid."""
    xmin, ymin, xmax, ymax = box
    c0 = max(0, int(math.floor((xmin - dem.xmin) / dem.xres + 1e-9)))
    c1 = min(dem.ncol, int(math.ceil((xmax - dem.xmin) / dem.xres - 1e-9)))
    r0 = max(0, int(math.floor((dem.ymax - ymax) / dem.yres + 1e-9)))
    r1 = min(dem.nrow, int(math.ceil((dem.ymax - ymin) / dem.yres - 1e-9)))
    return Raster(dem.values[r0:r1, c0:c1].copy(), dem.xmin + c0 * dem.xres,
                  dem.ymax - r0 * dem.yres, dem.xres, dem.yres, dem.crs)


def ele_correction(data, dem=None, z=None, extract="bilinear", replace=True, pos_error=10):
    """Replace `ele` with DEM values (or add them as `ele_dem`).

    Without a `dem`, the elevation is fitted along the track, with a position error of `pos_error` metres across it;
    0 reads the DEM at every reading.
    """
    if extract not in ("bilinear", "simple"):
        raise ValueError("'extract' must be 'bilinear' or 'simple'")
    check_columns(data, ["lon", "lat"], "ele_correction")
    if z is not None:
        warnings.warn("'z' is ignored: the DEM is no longer read from the Terrain Tiles.")
    lon = np.asarray(data["lon"], dtype=float)
    lat = np.asarray(data["lat"], dtype=float)

    if dem is None:
        # by squares of a quarter of a degree, each in its UTM zone: long streams, and
        # stray readings, need no larger grid
        ele = np.full(len(lon), np.nan)
        slope = np.full((len(lon), 2), np.nan)
        square = np.stack([np.floor(lon * 4), np.floor(lat * 4)], axis=1)
        ok = ~np.isnan(square).any(axis=1)
        for k in np.unique(square[ok], axis=0):
            i = np.flatnonzero((square == k).all(axis=1))
            grid = _copernicus_dem({"lon": lon[i], "lat": lat[i]}, buffer=0)
            ele[i] = _extract_1m(grid, lon[i], lat[i], extract)
            slope[i] = _slope_dem(grid, lon[i], lat[i])
        if pos_error > 0:
            ele = _fit_track(lon, lat, ele, slope, segment_id(data), pos_error)
    else:
        dem = _as_raster(dem)
        pts = _project(lon, lat, "EPSG:4326", dem.crs)
        ele = (extract_bilinear if extract == "bilinear" else extract_simple)(dem, pts[:, 0], pts[:, 1])
    if np.isnan(ele).any():
        warnings.warn(f"{int(np.isnan(ele).sum())} readings fall outside the DEM or in its empty cells and get NA elevation.")
    data = data.copy()
    if replace:
        data["ele"] = ele
    else:
        data["ele_dem"] = ele
    return data

"""Rebuild F475W profiles and add synthetic point sources to the observed field."""

import hashlib
import tempfile
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as nd
from scipy.signal import fftconvolve

HERE = Path(__file__).resolve().parent
SCALE = 0.05  # ACS drizzled arcsec per pixel
# Median 2023 minus 2022 shifts of 75 matched HAP sources within 5 arcsec.
SHIFT = (0.0014144543930081355, 0.015901361149417426)


def inputs(cache):
    cache.mkdir(parents=True, exist_ok=True)
    for row in pd.read_csv(HERE / "products.csv").itertuples():
        p = cache / row.product
        if not p.exists():
            with tempfile.NamedTemporaryFile(dir=cache, delete=False) as tmp:
                tmp_path = Path(tmp.name)
                try:
                    with urlopen(row.url, timeout=180) as r:
                        while block := r.read(1048576):
                            tmp.write(block)
                    tmp.close()
                    check(tmp_path, row.sha256)
                    tmp_path.replace(p)
                finally:
                    tmp_path.unlink(missing_ok=True)
        check(p, row.sha256)
    return sorted(
        cache / r.product
        for r in pd.read_csv(HERE / "products.csv").itertuples()
        if r.product.endswith(".fits")
    )


def check(p, expected):
    with p.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != expected:
            raise ValueError(f"Checksum mismatch for {p.name}")


def frame(fn):
    """Stack field profiles with a 0.2 arcsec enclosed energy fraction of 0.84."""
    t = pd.read_csv(
        fn.with_name(fn.name.replace("_drc.fits", "_point-cat.ecsv")),
        sep=r"\s+",
        comment="#",
    )
    with fits.open(fn) as f:
        h = f["SCI"].header
        w = WCS(h)
        a = f["SCI"].data
        wt = f["WHT"].data
        zp = -2.5 * np.log10(h["PHOTFLAM"]) - 5 * np.log10(h["PHOTPLAM"]) - 2.408
        ex = f[0].header["EXPTIME"]
        x0, y0 = map(float, w.world_to_pixel_values(10.5638, 41.1135))
        i, j = round(x0), round(y0)
        tile = a[j - 220 : j + 221, i - 220 : i + 221].astype(float)
        weights = wt[j - 220 : j + 221, i - 220 : i + 221].astype(float)
        xx, yy = w.world_to_pixel_values(t.RA, t.DEC)
        use = (
            (t.Flags <= 1)
            & (t.CI > 0.8)
            & (t.CI < 1.28)
            & (t.MagAp2 > 19.8)
            & (t.MagAp2 < 23)
            & (abs(x0 - xx) + abs(y0 - yy) > 500)
        )
        sel = t[use].nsmallest(160, "MagAp2").index
        Y, X = np.mgrid[-10:11, -10:11]
        r = np.hypot(X, Y)
        cut = []
        for k in sel:
            x, y = xx[k], yy[k]
            ix, iy = round(x), round(y)
            raw = a[iy - 14 : iy + 15, ix - 14 : ix + 15].astype(float)
            if raw.shape != (29, 29) or np.any(~np.isfinite(raw)):
                continue
            raw -= np.median(raw)
            x1, y1 = x - ix, y - iy
            for _ in range(5):
                rr = (X - x1) ** 2 + (Y - y1) ** 2
                g = np.exp(-rr / 3) * raw[4:-4, 4:-4]
                x1 = (g * X).sum() / g.sum()
                y1 = (g * Y).sum() / g.sum()
            if np.hypot(x1 + ix - x, y1 + iy - y) > 0.45:
                continue
            z = nd.map_coordinates(raw, [14 + Y + y1, 14 + X + x1], order=3)
            z -= np.median(z[(r >= 6) & (r <= 9)])
            if np.max(z[r > 4]) > 0.35 * z[10, 10]:
                continue
            cut.append(z / z[r <= 4].sum() * 0.84)
        print(fn.name, len(cut), "profile stars")
        psf = np.maximum(np.median(cut, axis=0), 0)
        psf[r > 6] = 0
        psf *= 0.84 / psf[r <= 4].sum()
    # Filter in units of a 26 AB star and remove the local background.
    broad = np.exp(-0.5 * (X * X + Y * Y) / 3.5**2)
    kernel = psf - psf.sum() * broad / broad.sum()
    kernel /= np.sum(kernel * psf)
    bad = (weights == 0) | ~np.isfinite(tile)
    tile = np.where(bad, nd.median_filter(np.nan_to_num(tile), size=3), tile)
    norm = 10 ** (0.4 * (26 - zp))
    signal = fftconvolve(tile, kernel[::-1, ::-1], mode="same") * norm
    de, dn = SHIFT if "16796" in fn.name else (0, 0)
    return {
        "psf": psf,
        "kernel": kernel,
        "signal": signal,
        "norm": norm,
        "wt": weights,
        "exp": ex,
        "x": x0 - i + 220 - de / SCALE,
        "y": y0 - j + 220 + dn / SCALE,
    }


def above(frame, east, north, radius, blur):
    """Cache the local sky, shifted unit profiles and the peak of the real image."""
    f = frame
    x = f["x"] - east / SCALE
    y = f["y"] + north / SCALE
    ix = np.rint(x).astype(int)
    iy = np.rint(y).astype(int)
    yy, xx = np.mgrid[-7:8, -7:8]
    shifted = nd.map_coordinates(
        nd.gaussian_filter(f["psf"], blur),
        [
            10 + yy[None] - (y - iy)[:, None, None],
            10 + xx[None] - (x - ix)[:, None, None],
        ],
        order=3,
    )
    shifted = np.clip(shifted, 0, None)
    model = shifted * (f["psf"].sum() / shifted.sum(axis=(1, 2)))[:, None, None]
    expo = np.clip(f["wt"][iy, ix], 20, f["exp"])[:, None, None]
    yy, xx = np.mgrid[-3:4, -3:4]
    Y = iy[:, None, None] + yy
    X = ix[:, None, None] + xx
    base = f["signal"][Y, X]
    inside = (
        np.hypot(
            (f["x"] - X) * SCALE - east[:, None, None],
            (Y - f["y"]) * SCALE - north[:, None, None],
        )
        <= 0.08
    )
    Y, X = np.indices(f["signal"].shape)
    field = (
        np.hypot((f["x"] - X) * SCALE + 0.94, (Y - f["y"]) * SCALE - 0.17)
        < radius + 0.15
    )
    peak = f["signal"][field].max()

    def trial(rng, mag):
        flux = 10 ** (0.4 * (26 - mag)) / f["norm"]
        added = rng.poisson(flux * model * expo) / expo
        # The central 7x7 pixels of the full convolution are sufficient for 0.08 arcsec.
        response = fftconvolve(
            added, f["kernel"][None, ::-1, ::-1], mode="full", axes=(1, 2)
        )[:, 14:21, 14:21]
        return np.where(inside, base + response * f["norm"], -np.inf).max(axis=(1, 2))

    return peak, trial


def positions(rng, n):
    theta = rng.random(n) * 2 * np.pi
    r = np.sqrt(rng.random(n))
    return r, np.cos(theta), np.sin(theta)


def experiment(frames, positions, radius, blur):
    r, cs, sn = positions
    east = -0.94 + radius * r * cs
    north = 0.17 + radius * r * sn
    peaks, trials = zip(*(above(f, east, north, radius, blur) for f in frames))
    print("radius", radius, "blur", blur, "observed maxima", *peaks)

    def count(rng, mag):
        return np.count_nonzero(
            np.logical_and.reduce([trial(rng, mag) > max(peaks) for trial in trials])
        )

    return count


def simulate(cache):
    frames = [frame(p) for p in inputs(cache)]
    rng = np.random.default_rng(831472)
    placements = positions(rng, 1500)
    rows = []
    for blur in (0.0, 0.55):
        count = experiment(frames, placements, 1.5, blur)
        for mag in (22.0, 22.5, 23.0, 23.25, 23.5, 24.0):
            rows.append((blur, mag, 1500, count(rng, mag)))
    b = pd.DataFrame(rows, columns=["blur", "mag", "trials", "exceed_both"])
    rng = np.random.default_rng(831472)
    placements = positions(rng, 1000)
    samples = pd.read_csv(HERE / "comparisons.csv").drop_duplicates("HMXB")
    rows = []
    for radius, dims in [(1.5, [0, 0.5, 1, 2]), (3.0, [0])]:
        count = experiment(frames, placements, radius, 0.55)
        for dim in dims:
            for t in samples.itertuples():
                rows.append(
                    (t.HMXB, t.g, radius, float(dim), 1000, count(rng, t.g + dim))
                )
    c = pd.DataFrame(
        rows, columns=["HMXB", "g", "radius", "extra_mag", "trials", "above_both"]
    )
    return b, c

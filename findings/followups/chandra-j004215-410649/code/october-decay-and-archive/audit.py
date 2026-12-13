"""Recheck the tables offline, or use --full for verified public archive inputs.
Python 3.12, NumPy 2.5, SciPy 1.18, Astropy 8. Run from the SkyDex checkout.
"""
import argparse
import csv
import gzip
import hashlib
import io
import re
import tarfile
import time
import urllib.request
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import least_squares
from scipy.stats import binom, chi2

HERE = Path(__file__).resolve().parent
PARENT = HERE.parents[1].name
SOURCE = SkyCoord(10.5638, 41.1135, unit="deg")
OBS = ("27694", "27491", "27695")


def read_csv(path):
    with path.open(encoding="utf8") as fp:
        return list(csv.DictReader(fp))


def fetch(cache, name, url, digest):
    if Path(name).name != name or not url.startswith("https://heasarc.gsfc.nasa.gov/FTP/"):
        raise ValueError(name)
    path = cache / name
    if not path.exists():
        for attempt in range(3):
            try:
                with urllib.request.urlopen(url, timeout=150) as response:
                    raw = response.read()
                break
            except OSError:
                if attempt == 2:
                    raise
                time.sleep(2 ** attempt)
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError("Archive version changed: " + name)
        path.write_bytes(raw)
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError("Checksum mismatch: " + name)
    return path


def fade():
    path = HERE.parents[3] / "code" / PARENT / "counts.csv"
    rows = {r["obs"]: r for r in read_csv(path) if r["target"] == "A"}

    def column(key):
        return np.array([float(rows[o][key]) for o in OBS])

    t = column("mjd_utc")
    t -= t[0]
    n, k = column("inside"), column("annulus")
    y = (n - k / 5) * 1000 / column("seconds")
    err = np.sqrt(n + k / 25) * 1000 / column("seconds")
    print("Days, net counts/ks, counting sigma")
    print(np.column_stack((t, y, err)).round(6))
    ratio = y[-1] / y[0]
    sigma = ratio * np.hypot(err[0] / y[0], err[-1] / y[-1])
    print("Fractional drop and sigma", 1 - ratio, sigma)
    for label, model, initial in [
        ("linear", lambda p: p[0] + p[1] * t, [158, -3]),
        ("exponential", lambda p: p[0] * np.exp(-t / p[1]), [158, 45]),
    ]:
        fit = least_squares(lambda p: (model(p) - y) / err, initial)
        # Absolute counting errors, no rescaling by the residuals.
        se = np.sqrt(np.diag(np.linalg.inv(fit.jac.T @ fit.jac)))
        print(label, "parameters", fit.x, "sigma", se, "chi2", 2 * fit.cost)
    return y[0] / 1000


def check_camera(row, cache):
    def product(field, digest):
        url = row["url"].replace("IMAGE_", field)
        file = fetch(cache, url.split("/")[-1], url, row[digest])
        raw = file.read_bytes()
        if raw.startswith(b"\x1f\x8b"):
            raw = gzip.decompress(raw)
        with fits.open(io.BytesIO(raw)) as hd:
            wcs = WCS(hd[0].header)
            x, y = wcs.world_to_pixel(SOURCE)
            return hd[0].data.astype(float), x, y, abs(wcs.pixel_scale_matrix[0, 0]) * 3600

    a, x, y, scale = product("IMAGE_", "sha")
    b, xx, yy, step = product("EXPMAP", "shaexp")
    assert np.hypot(x - xx, y - yy) < 0.05 and a.shape == b.shape
    assert np.isclose(step, scale) and np.all(a == np.rint(a)) and a.min() >= 0
    j, i = np.indices(a.shape)
    radius = np.hypot(i - x, j - y) * scale
    on = radius < 14
    off = (radius > 23) & (radius < 39)
    assert b[on].sum() > 0 and b[off].sum() > 0
    alpha = b[on].sum() / b[off].sum()
    assert a[on].sum() == int(row["n"]) and a[off].sum() == int(row["k"])
    assert np.isclose(float(row["bg"]), alpha * a[off].sum())


def xmm(cache):
    # One record per usable broad-band camera product. n and k are aperture
    # and annulus counts. bg is k times the ratio of summed exposure maps.
    rows = read_csv(HERE / "xmm.csv")
    assert len(rows) == len({r["url"] for r in rows}) == 131
    if cache is not None:
        warnings.filterwarnings("ignore", category=FITSFixedWarning)
        with ThreadPoolExecutor(4) as pool:
            list(pool.map(lambda row: check_camera(row, cache), rows))
    groups = {}
    for row in rows:
        n, k, bg = int(row["n"]), int(row["k"]), float(row["bg"])
        p = binom.sf(n - 1, n + k, bg / (k + bg)) if k else float(row["p"])
        assert np.isclose(p, float(row["p"]))
        groups.setdefault(row["obs"], []).append(p)
    # Fisher combination is approximate for discrete camera tests.
    joint = [chi2.sf(-2 * np.log(ps).sum(), 2 * len(ps)) for ps in groups.values()]
    print("XMM visits, images, counts, expected, smallest nominal visit p",
          len(groups), len(rows), sum(int(r["n"]) for r in rows),
          sum(float(r["bg"]) for r in rows), min(joint))


def luminosity(cache, rate):
    url = "https://heasarc.gsfc.nasa.gov/FTP/software/tools/pimms4_15a.tar.gz"
    path = fetch(cache, "pimms.tar.gz", url,
                 "2449bed3a208bf8499b71d63d229336d6048b202bec04999a95240988d09f9d0")
    with tarfile.open(path) as pack:
        e, area = np.loadtxt(pack.extractfile("./data/chandra_hrc-i_.area")).T
        code = pack.extractfile("./source/tranmm.f").read().decode()

    def coeff(key):
        text = re.search("DATA " + key + "/(.*?)/", code, re.S).group(1)
        return np.array([float(x) for x in text.replace("+", "").split(",")])

    ix = np.searchsorted(coeff("EX"), e).clip(max=13)
    sigma = 1e-24 * (coeff("C0")[ix] + e * coeff("C1")[ix] + e**2 * coeff("C2")[ix]) / e**3
    band = (e >= .3) & (e <= 7)

    def unit(s):
        return s / np.trapezoid((s * e)[band], e[band])

    # Williams et al. 2006, r2-67 on 2001 October 5. Approximate disk
    # photon shape for T proportional to radius**(-3/4), plus power law.
    u = np.geomspace(.001, 600, 50000)
    integral = -cumulative_trapezoid((u**(5/3) / np.expm1(u))[::-1], u[::-1], initial=0)[::-1]
    disk = e**(-2/3) * np.interp(e / .48, u, integral)
    shape = .84 * unit(disk) + .16 * unit(e**-2.9)
    flux = rate * 1.60217663e-9 / np.trapezoid(shape * np.exp(-sigma * 1.2e21) * area, e)
    print("Illustrative unabsorbed 0.3-7 keV erg/s", 4 * np.pi * (780 * 3.08567758e21)**2 * flux)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="also remeasure images and events, and repeat planning conversion")
    parser.add_argument("--cache", type=Path, default=Path("skydex-archive-cache"))
    args = parser.parse_args()
    if args.full:
        args.cache.mkdir(parents=True, exist_ok=True)
    rate = fade()
    xmm(args.cache if args.full else None)
    if args.full:
        from pulse import timing
        luminosity(args.cache, rate)
        for row in read_csv(HERE / "chandra.csv"):
            fetch(args.cache, row["file"], row["url"], row["sha256"])
        timing(args.cache, OBS, SOURCE)

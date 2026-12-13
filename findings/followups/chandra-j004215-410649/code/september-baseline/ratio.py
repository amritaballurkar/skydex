"""Recompute count-rate bounds for Chandra J004215.3+410649 using public event files."""
import argparse
import csv
import hashlib
import gzip
import io
from pathlib import Path
import sys
from urllib.request import urlopen

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import brentq
from scipy.special import betainc, gammaln, softmax

HERE = Path(__file__).resolve().parent
CENTERS = [(10.5638, 41.1135), (10.56345, 41.11355)]


def extract(row, folder):
    url = row["url"]
    buf = (folder / url.split("/")[-1]).read_bytes() if folder else urlopen(url, timeout=180).read()
    if hashlib.sha256(buf).hexdigest() != row["sha256"]:
        raise ValueError("Event file hash mismatch for " + row["obs"])
    with fits.open(io.BytesIO(gzip.decompress(buf))) as hd:
        ev = hd["EVENTS"]
        d, h = ev.data, ev.header
        assert int(h["OBS_ID"]) == int(row["obs"]) and h["INSTRUME"] == "HRC"
        axes = [list(map(str.upper, ev.columns.names)).index(k) + 1 for k in ("X", "Y")]
        w = WCS(naxis=2)
        for field, tag in [("crpix","CRPX"), ("crval","CRVL"), ("cdelt","CDLT"), ("ctype","CTYP")]:
            setattr(w.wcs, field, [h[f"T{tag}{i}"] for i in axes])
        good = (d["PI"] >= 20) & (d["PI"] <= 200)
        xy = np.column_stack([d[k][good] for k in ("X", "Y")]).astype(float)
        positions = w.all_world2pix(CENTERS, 1)
        return h["EXPOSURE"], [np.linalg.norm((xy - p) * w.wcs.cdelt * 3600, axis=1)
                              for p in positions]


def mixture(n, m, alpha):
    # n events on, m off. Independent flat priors on the nonnegative
    # expected source and background counts. Marginalize the background.
    k = np.arange(n + 1)
    w = softmax(gammaln(n - k + m + 1) - gammaln(n - k + 1)
                - (n - k) * np.log1p(1 / alpha))
    keep = w > 1e-17
    return k[keep] + 1, w[keep] / w[keep].sum()


def upper(on, off, t, alpha):
    # Conditional source means in counts are independent unit-rate gammas.
    # For their ratio use the beta CDF, then average over both allocations.
    a, u = mixture(sum(on[:-1]), sum(off[:-1]), alpha)
    b, v = mixture(on[-1], off[-1], alpha)

    def cdf(r):
        z = r * sum(t[:-1]) / t[-1]
        return u @ betainc(a[:, None], b[None, :], z / (1 + z)) @ v
    return brentq(lambda x: cdf(x) - 0.95, 0, 1)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--raw", type=Path, help="Original gzip files, named as in inputs.csv")
    args = parser.parse_args()
    with (HERE / "inputs.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert [r["obs"] for r in rows] == ["23872", "28911", "27694"]
    t, radii = zip(*(extract(r, args.raw) for r in rows))
    out = csv.writer(sys.stdout)
    out.writerow(["ra","dec","radius_arcsec","background_scale","sep_on","sep_off",
                  "oct_on","oct_off","upper95_percent","lower95_fold"])
    for j, (ra, dec) in enumerate(CENTERS):
        for radius in (6.5, 10, 13, 16, 20):
            on = [int(np.sum(d[j] < radius)) for d in radii]
            off = [int(np.sum((d[j] > 26) & (d[j] < 39))) for d in radii]
            for scale in ([0.9, 1, 1.1] if radius == 13 else [1]):
                alpha = scale * radius**2 / (39**2 - 26**2)
                q = upper(on, off, t, alpha)
                out.writerow([ra, dec, radius, scale, sum(on[:2]), sum(off[:2]), on[2],
                              off[2], round(100*q, 5), round(1/q, 3)])


if __name__ == "__main__":
    main()

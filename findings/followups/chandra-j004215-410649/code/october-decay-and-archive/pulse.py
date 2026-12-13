"""Timing diagnostics for audit.py. Uses the three checked HRC-I event lists."""
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.fft import rfft
from scipy.interpolate import CubicSpline
from scipy.stats import chi2, kstest

GRID, RATE = 32768, 16
LO, HI = int(.05 * GRID) + 1, 2 * GRID + 1


def visit(cache, obs, source):
    with fits.open(cache / (obs + ".fits.gz")) as hd:
        events = hd["EVENTS"]
        h = events.header
        assert h["TIMESYS"] == "TT" and h["MJDREF"] == 50814
        w = WCS(naxis=2)
        for key in ("crpix", "crval", "cdelt", "ctype"):
            prop = dict(crpix="TCRPX", crval="TCRVL", cdelt="TCDLT", ctype="TCTYP")[key]
            setattr(w.wcs, key, [h[prop + str(j)] for j in (19, 20)])
        x, y = w.all_world2pix(source.ra.deg, source.dec.deg, 1)
        e = events.data
        r = np.hypot(e["x"].astype(float) - x, e["y"].astype(float) - y) * abs(w.wcs.cdelt[0]) * 3600
        good = (e["pi"] >= 20) & (e["pi"] <= 200)
        t = np.sort(e["time"][good & (r < 13)])
        k = np.count_nonzero(good & (r > 26) & (r < 39))
        start, end = hd["GTI"].data["start"], hd["GTI"].data["stop"]
    assert np.all(np.searchsorted(start, t) - np.searchsorted(end, t) == 1)
    # Empirical event times against cumulative live exposure in good intervals.
    d = fits.getdata(cache / (obs + "dtf.fits.gz"))
    edges = np.unique(np.r_[start, end, (d["time"][1:] + d["time"][:-1]) / 2])
    mid = (edges[1:] + edges[:-1]) / 2
    live = np.interp(mid, d["time"], d["dtf"])
    live *= np.searchsorted(start, mid) - np.searchsorted(end, mid)
    cum = np.r_[0, np.cumsum(np.diff(edges) * live)]
    p = kstest(np.interp(t, edges, cum) / cum[-1], "uniform").pvalue
    print(obs, "inside, annulus, uniformity p", len(t), k, p)

    # Approximate geometric barycentric correction from spacecraft and Earth.
    epoch = start[0]
    grid = epoch + np.arange(-30, end[-1] - epoch + 60, 30.)
    tm = Time(50814., grid / 86400, format="mjd", scale="tt")
    earth = get_body_barycentric("earth", tm.tdb).xyz.to_value("m")
    for name in ("orbitf812549105N001_eph1.fits.gz", "orbitf814363505N001_eph1.fits.gz"):
        orb = fits.getdata(cache / name)
        if orb["time"][0] < grid[0] < grid[-1] < orb["time"][-1]:
            break
    else:
        raise ValueError("No matching orbit")
    sat = np.array([CubicSpline(orb["time"], orb[k])(grid) for k in "XYZ"])
    delay = source.cartesian.xyz.value @ (earth + sat) / 299792458 + tm.delta_tdb_tt
    dt = CubicSpline(grid, delay)(epoch)
    return t - epoch + CubicSpline(grid, delay)(t) - dt, epoch + dt


def templates():
    # Trial orbital period in hours, projected light seconds and phase in cycles.
    for period in (1.5, 2, 3, 4.15, 5, 6, 8, 12, 18, 24, 36, 48):
        for x in (.15, .3, .6, 1.2, 2.4, 4.8, 9.6):
            if (x / 499.)**3 / (period / 8766.)**2 > 3:
                continue
            n = 12 if x <= .3 else 24 if x <= 1.2 else 48
            for phase in np.arange(n) / n:
                yield period, x, phase
    for accel in np.arange(-30, 31) * 1e-8:
        yield 0, accel, 0


def search(data, trial):
    period, x, phase = trial
    times, powers = [], []
    for t, epoch in data:
        if period:
            shifted = t - x * np.sin(2 * np.pi * ((t + epoch) / (period * 3600) + phase))
        else:
            shifted = t - .5 * x * (t - 5000)**2
        times.append(shifted)
        bins = np.rint((shifted + 16) * RATE).astype(int)
        spec = rfft(np.bincount(bins).astype(np.float32), n=RATE * GRID)[LO:HI]
        powers.append(2 / len(t) * abs(spec)**2)

    # Refine the eight strongest grid cells per statistic using unbinned times.
    out = []
    for i, power in enumerate(powers + [sum(powers)]):
        ids = np.argpartition(power, -8)[-8:] + LO
        selected = times if i == 3 else [times[i]]
        z = sum(2 / len(t) * abs(np.exp(2j * np.pi / GRID * np.outer(ids, t)).sum(axis=1))**2
                for t in selected)
        k = z.argmax()
        out.append((z[k], GRID / ids[k]))
    return out


def timing(cache, observations, source):
    visits = [visit(cache, obs, source) for obs in observations]
    assert [len(t) for t, _ in visits] == [1641, 1496, 1049]
    data = [(t, epoch - visits[0][1]) for t, epoch in visits]
    bank = list(templates())
    n = len(bank) * (HI - LO) * 4
    print("Templates, total grid tests", len(bank), n)
    with ThreadPoolExecutor(4) as pool:
        result = np.array(list(pool.map(lambda trial: search(data, trial), bank)))
    for j, name in enumerate((*observations, "sum")):
        z, period = result[result[:, j, 0].argmax(), j]
        threshold = chi2.isf(.01 / n, 6 if j == 3 else 2)
        print(name, "power, period in s, conservative 1% threshold", z, period, threshold)

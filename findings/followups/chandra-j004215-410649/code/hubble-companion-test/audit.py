"""Audit derived astrometry, field crowding, and F475W injection results."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
CENTER = np.array([-0.94, 0.17])


def design(d):
    # Small translation, rotation and scale on the tangent plane.
    x, y = d.x.to_numpy() / 600, d.y.to_numpy() / 600
    one = np.ones_like(x)
    zero = np.zeros_like(y)
    return np.stack(
        [np.column_stack([one, zero, -y, x]), np.column_stack([zero, one, x, y])],
        axis=1,
    )


def residual(ref, target):
    X = design(ref)
    Y = ref[["east", "north"]].to_numpy()
    s = np.sqrt(ref.err.to_numpy() ** 2 + 0.09**2 + (ref.r0.to_numpy() / 2.45) ** 2)
    w = 1 / s
    for _ in range(15):
        beta = np.linalg.lstsq(
            (X * w[:, None, None]).reshape(-1, 4), (Y * w[:, None]).ravel(), rcond=None
        )[0]
        z = np.linalg.norm(Y - X @ beta, axis=1) / s
        w = 1 / s / np.sqrt(1 + (z / 2.5) ** 2)
    return (target[["east", "north"]].to_numpy() - design(target) @ beta)[0]


def registration():
    """Input is a reduced table of HRC-I field centroids, in arcsec except theta (arcmin).
    x,y are expected tangent plane positions. east,north are observed minus expected.
    r0 is the catalog error radius. err is the internal centroid error.
    See the follow-up for filtering, centroid weights and reference selection.
    """
    offsets = []
    held = []
    for obs, g in pd.read_csv(HERE / "centroids.csv").groupby("obs", sort=False):
        is_target = g.name == "A"
        if is_target.any():
            z = residual(g[~is_target], g[is_target])
            print(obs, len(g) - 1, "references, corrected E,N", z.round(3))
            offsets.append(z)
        else:
            for i in g.index[g.theta.between(8, 13, inclusive="left")]:
                z = residual(g.drop(i), g.loc[[i]])
                held.append((g.at[i, "name"], np.linalg.norm(z)))
    print("Mean E,N", np.mean(offsets, axis=0))
    np.testing.assert_allclose(np.mean(offsets, axis=0), CENTER, atol=0.005)
    names, r = zip(*held)
    print(
        "Control detections / sources / median and 90th percentile",
        len(r),
        len(set(names)),
        np.quantile(r, [0.5, 0.9]),
    )


def field():
    """PHAST bricks 25 and 27, both optical GST flags T.
    Includes all such rows within 1.5 arcsec and only blue ones out to 9.6 arcsec.
    East = (RA - 10.5638)*2712, north = (Dec - 41.1135)*3600 in arcsec.
    g,i are F475W and F814W Vega magnitudes shifted by -0.10716 and +0.43119.
    """
    t = pd.read_csv(HERE / "field.csv")
    xy = t[["east", "north"]].to_numpy()
    local = np.linalg.norm(xy - CENTER, axis=1) < 1.5
    blue = t.g - t.i < 0.5
    print(
        "Local good, blue, brightest F475W AB",
        local.sum(),
        sum(blue & local),
        t.g[local].min(),
    )
    tree = cKDTree(xy[blue])
    a = np.mgrid[-9:9:0.05, -9:9:0.05].reshape(2, -1).T
    r = np.linalg.norm(a, axis=1)
    grid = a[(r > 3) & (r < 8)] + CENTER
    n = tree.query_ball_point(grid, 1.5, return_length=True)
    print(
        "Fraction of comparison circles at least as rich in blue entries",
        np.mean(n >= sum(blue & local)),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full",
        action="store_true",
        help="Rebuild F475W simulations using about 720 MiB of MAST products",
    )
    parser.add_argument("--cache", type=Path, default=Path("acs-cache"))
    args = parser.parse_args()
    registration()
    field()
    b = pd.read_csv(HERE / "brightness.csv")
    c = pd.read_csv(HERE / "comparisons.csv")
    if args.full:
        from inject import simulate

        b2, c2 = simulate(args.cache)
        pd.testing.assert_frame_equal(b, b2, check_dtype=False)
        pd.testing.assert_frame_equal(c, c2, check_dtype=False)
        print("Both simulation tables reproduced")
    print("Percentage brighter in both visits")
    print(
        b.assign(percent=100 * b.exceed_both / b.trials)
        .pivot(index="mag", columns="blur", values="percent")
        .round(3)
    )
    print("Candidate templates above threshold in at least 90% of placements")
    print(
        c.assign(above=c.above_both >= 0.9 * c.trials)
        .groupby(["radius", "extra_mag"])
        .above.agg(["sum", "size"])
    )


if __name__ == "__main__":
    main()

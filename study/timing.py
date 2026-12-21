"""Transit clock experiment for TOI-7041 b. Zeel Patel, December 2026.
Times are BTJD unless labeled BJD. One day = 1,440 minutes.
"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent
PAPER = (3160.393, 9.691)
EXOFOP = (3160.362835, 9.69946657672456)
SEED = (3160.38, 9.6978)
TRAIN = [1, 2, 28, 29, 68, 69, 95, 96]
TEST = [103, 104, 106]
REF = 107
MIN = 1440
JD = 2457000


@dataclass
class Event:
    sector: int
    cycle: int
    t: np.ndarray
    y: np.ndarray
    w: np.ndarray
    q: np.ndarray

    def remove(self, x):
        """Remove the polynomial in weighted space, for one or many columns."""
        return x - self.q @ (self.q.T @ x)


def clock(pair, n):
    return pair[0] + pair[1] * n


def events(
    sectors, test=False, comparison=False, degree=2, half_width=None, data="photometry.csv"
):
    s, t, primary, alt, minutes = np.loadtxt(ROOT / data, delimiter=",", skiprows=1).T
    y = alt if comparison else primary
    pair = PAPER if test else SEED
    width = half_width or (2.1 if test else 1.25)
    selected = []
    for sector in sectors:
        index = s == sector
        for n in np.unique(np.rint((t[index] - pair[0]) / pair[1]).astype(int)):
            x = t - clock(pair, n)
            use = index & (abs(x) < width)
            exposed = minutes[use].sum()
            if test:
                if exposed < 0.60 * 2 * width * MIN:
                    continue
            elif (
                exposed < 0.70 * 2 * width * MIN
                or minutes[use & (abs(x) < 0.39)].sum() < 0.75 * 0.78 * MIN
            ):
                continue
            w = np.sqrt(minutes[use] / 15.0)
            q, _ = np.linalg.qr(w[:, None] * np.vander(x[use], degree + 1))
            selected.append(Event(sector, int(n), t[use], y[use], w, q))
    return selected


def template(x, duration, limb=0.50):
    """Symmetric timing template, unit center, sloped limb and 2.8% ramp per edge."""
    r = abs(2 * x / duration)
    return np.clip((1 - r) / 0.056, 0, 1) * (
        1 - limb + limb * np.sqrt(np.maximum(0, 1 - r * r))
    )


def stats(event, center, duration, limb=0.5):
    h = template(event.t - center, duration, limb)
    H = event.remove(h * event.w)
    Y = event.remove(event.w * event.y)
    return -(Y @ H), H @ H


def fit(es, limb=0.50):
    """Optimize epoch, period, and duration. Profile out baselines and a common depth."""

    def params(u):
        return SEED[0] + u[0] / 24, SEED[1] + u[1] / (24 * 150), u[2] / 24

    def objective(u, detail=False):
        t0, p, d = params(u)
        a, b = np.sum([stats(e, t0 + p * e.cycle, d, limb) for e in es], axis=0)
        return float(a / b) if detail else -float(max(0, a) ** 2 / b / 1e6)

    starts = [[x, v, 15.6] for x, v in [(0, 0), (0, -1), (0, 1)]]
    results = [
        minimize(
            objective,
            u,
            method="Powell",
            bounds=[(-3, 3), (-4, 4), (13, 18)],
            options={"xtol": 1e-5, "ftol": 1e-8},
        )
        for u in starts
    ]
    best = min(results, key=lambda a: a.fun)
    assert best.success
    return np.array([*params(best.x), objective(best.x, True)])


def profile(es, p, duration, limb=0.50):
    """Profile a common clock offset freely over +/-30h relative to the paper at cycle 107.
    The slope (period) and duration are frozen. Test flux never modifies the slope.
    """
    grid = np.arange(-1800, 1801, 2) / MIN
    ab = np.empty((2, len(es), len(grid)))
    for i, e in enumerate(es):
        t = e.t - (clock(PAPER, REF) + (e.cycle - REF) * p)
        Y = e.remove(e.y * e.w)
        for j in range(0, len(grid), 200):
            sl = slice(j, j + 200)
            H = e.remove(template(t[:, None] - grid[sl], duration, limb) * e.w[:, None])
            ab[0, i, sl] = -Y @ H
            ab[1, i, sl] = (H * H).sum(axis=0)
    return grid, ab


def best(grid, ab, counts=None):
    if counts is None:
        counts = np.ones(ab.shape[1])
    a, b = counts @ ab[0], counts @ ab[1]
    scores = np.maximum(0, a) ** 2 / np.maximum(1e-9, b)
    i = scores.argmax(axis=-1)
    return grid[i], np.take_along_axis(a / np.maximum(1e-9, b), np.expand_dims(i, -1), -1)[
        ..., 0
    ]

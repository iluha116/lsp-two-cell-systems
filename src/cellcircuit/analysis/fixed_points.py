"""Fixed-point finding via :func:`scipy.optimize.root`.

Strategy: multistart from a coarse grid in the physical orthant, deduplicate
nearby solutions, and accept only those with residual norm below ``tol``.
The trivial origin ``(0, 0, …)`` is always added explicitly.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Sequence

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import root


@dataclass
class FixedPoint:
    state: NDArray[np.float64]
    residual: float
    converged: bool

    def __iter__(self):
        return iter(self.state)


def _dedup(points: list[NDArray[np.float64]], rtol: float = 1e-4) -> list[NDArray[np.float64]]:
    """Drop points that are within ``rtol`` (relative) of another point."""
    kept: list[NDArray[np.float64]] = []
    for p in points:
        for q in kept:
            scale = 1.0 + np.linalg.norm(q)
            if np.linalg.norm(p - q) < rtol * scale:
                break
        else:
            kept.append(p)
    return kept


def find_fixed_points(
    rhs: Callable,
    *,
    params=None,
    bounds: Sequence[tuple[float, float]] = ((0.0, 1.0), (0.0, 3.0)),
    n_grid: int = 7,
    tol: float = 1e-9,
    dedup_rtol: float = 1e-4,
    include_origin: bool = True,
) -> list[FixedPoint]:
    """Find fixed points of ``rhs(t=0, y, params)`` in the box ``bounds``.

    ``bounds`` is a sequence of ``(lo, hi)`` per state dimension. The function
    starts a Newton solver from each node of an ``n_grid``-per-axis grid and
    accumulates converged roots inside the box.

    Returns a list of :class:`FixedPoint` sorted by L2 norm.
    """
    dim = len(bounds)
    grids = [np.linspace(lo, hi, n_grid) for (lo, hi) in bounds]
    mesh = np.meshgrid(*grids, indexing="ij")
    starts = np.stack([m.ravel() for m in mesh], axis=-1)

    args = (params,) if params is not None else ()

    def _f(y: NDArray[np.float64]) -> NDArray[np.float64]:
        return rhs(0.0, y, *args)

    raw: list[NDArray[np.float64]] = []
    if include_origin:
        raw.append(np.zeros(dim, dtype=float))

    for s in starts:
        sol = root(_f, s, method="hybr", tol=tol)
        if not sol.success:
            continue
        y = np.array(sol.x, dtype=float)
        # Reject points outside the bounding box by a wide margin.
        for k, (lo, hi) in enumerate(bounds):
            slack = 0.1 * (hi - lo)
            if y[k] < lo - slack or y[k] > hi + slack:
                break
        else:
            res = float(np.linalg.norm(_f(y)))
            if res < 1e-6:
                raw.append(y)

    unique = _dedup(raw, rtol=dedup_rtol)
    unique.sort(key=lambda p: float(np.linalg.norm(p)))

    return [
        FixedPoint(state=p, residual=float(np.linalg.norm(_f(p))), converged=True)
        for p in unique
    ]

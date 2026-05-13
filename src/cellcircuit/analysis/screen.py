"""Parameter-screening loop: vary a parameter or set of parameters and record
the regime label (ON / OFF / ON-OFF / UNSTABLE / AXIS-ONLY) at each point.

This is the engine behind Adler Fig 3B / S4 (single-parameter sweeps) and
behind the combinatorial topology screening in :mod:`cellcircuit.topologies`.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Callable, Iterable, Mapping, Sequence

import numpy as np
from numpy.typing import NDArray

from .fixed_points import find_fixed_points
from .stability import classify


@dataclass
class ScreenResult:
    parameters: list[dict]
    regimes: list[str]
    n_fixed_points: list[int]


def screen_parameter(
    rhs_factory: Callable,
    base_params,
    sweeps: Mapping[str, Sequence[float]],
    *,
    bounds: Sequence[tuple[float, float]] = ((0.0, 1.0), (0.0, 3.0)),
    n_grid: int = 5,
) -> ScreenResult:
    """Run a Cartesian-product sweep over ``sweeps``.

    ``rhs_factory(params) → callable`` returns the scipy-compatible RHS for a
    given parameter dataclass. ``base_params`` is the dataclass instance to
    perturb. ``sweeps`` is a dict ``{field_name: values}``.

    For each point in the Cartesian product of ``sweeps``, the function:
      1. Creates a perturbed parameter dataclass via :func:`dataclasses.replace`.
      2. Finds fixed points in the box ``bounds``.
      3. Classifies the regime.

    Returns a :class:`ScreenResult` whose ``parameters`` / ``regimes`` lists
    are aligned (same length, same index).
    """
    keys = list(sweeps.keys())
    grids = [np.asarray(sweeps[k], dtype=float) for k in keys]
    mesh = np.meshgrid(*grids, indexing="ij")
    flat = np.stack([m.ravel() for m in mesh], axis=-1)

    out_params: list[dict] = []
    out_regimes: list[str] = []
    out_nfp: list[int] = []

    for row in flat:
        kw = {k: float(v) for k, v in zip(keys, row)}
        params = replace(base_params, **kw)
        rhs = rhs_factory(params)
        fps = find_fixed_points(rhs, params=None, bounds=bounds, n_grid=n_grid)
        # rhs_factory has already closed over params; pass None below so
        # classify doesn't double-bind args.
        _reports, regime = classify(rhs, fps, params=None)
        out_params.append(kw)
        out_regimes.append(regime)
        out_nfp.append(len(fps))

    return ScreenResult(parameters=out_params, regimes=out_regimes, n_fixed_points=out_nfp)

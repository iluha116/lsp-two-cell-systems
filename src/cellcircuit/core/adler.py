"""Adler dimensionless two-cell circuit.

Translates the Mathematica helpers ``f``, ``fNoCC``, ``fCC``, ``admodel`` from
``Figures of Adler et al.nb``.

Two API styles are provided:

- ``adler_field(t, y, params)``: a scipy-compatible 2-D vector-field with the
  QSS solved internally each call. This is the direct analogue of ``f`` and is
  what you want for ``solve_ivp`` and for ``streamplot``.

- ``adler_full_dae_rhs(t, y, params)``: the *full* DAE: 4 states
  ``(c12, c21, x1, x2)`` with the algebraic c12/c21 constraints turned into
  fast ODEs ``dc/dt = (c_qss - c) / τ`` (mass-matrix DAEs would be more
  faithful but solve_ivp doesn't support them; the small τ relaxation is
  equivalent for τ ≪ 1).
"""

from __future__ import annotations

from typing import Sequence

import numpy as np
from numpy.typing import NDArray

from .params import AdlerParams
from .qss import solve_qss, _feedback_factor, positive_root


def _adler_growth(x1: float, x2: float, c12: float, c21: float,
                  params: AdlerParams, *, cc_x1: bool, cc_x2: bool) -> tuple[float, float]:
    """Inner growth-rate computation given the QSS-resolved complexes.

    ``cc_x1`` / ``cc_x2`` toggle the carrying-capacity ``(1 − x)`` factors —
    the original ``f`` has ``cc_x1=True, cc_x2=False`` (Fig 1E), ``fNoCC`` has
    both False (Fig 2C), and ``fCC`` has both True (Fig 2C).
    """
    g1 = params.lam1 * c21 / (1.0 + c21)
    if cc_x1:
        g1 = g1 * (1.0 - x1)
    g2 = params.lam2 * c12 / (1.0 + c12)
    if cc_x2:
        g2 = g2 * (1.0 - x2)
    dx1 = x1 * (g1 - 1.0)
    dx2 = params.mu * x2 * (g2 - 1.0)
    return dx1, dx2


def adler_field(t: float, y: Sequence[float], params: AdlerParams) -> NDArray[np.float64]:
    """Canonical ``f`` from Adler et al. — Fig 1E, S1, Zhou Fig 5B.

    Signature matches ``scipy.integrate.solve_ivp`` (with ``args=(params,)``).
    """
    x1, x2 = float(y[0]), float(y[1])

    # 1. Guard against SciPy's root finder taking rogue steps into NaN/Inf
    if not np.isfinite(x1) or not np.isfinite(x2):
        return np.array([np.nan, np.nan], dtype=float)

    try:
        # 2. Attempt the QSS algebraic resolution
        c12, c21 = solve_qss(x1, x2, params)
    except RuntimeError:
        # 3. If extreme parameter sweeps cause Picard to fail, don't crash.
        # Return NaN so the root finder abandons this specific grid point safely.
        return np.array([np.nan, np.nan], dtype=float)

    dx1, dx2 = _adler_growth(x1, x2, c12, c21, params, cc_x1=True, cc_x2=False)
    return np.array([dx1, dx2], dtype=float)


def adler_field_nocc(t: float, y: Sequence[float], params: AdlerParams) -> NDArray[np.float64]:
    """``fNoCC`` from Fig 2C — proliferation *without* contact inhibition."""
    x1, x2 = float(y[0]), float(y[1])
    c12, c21 = solve_qss(x1, x2, params)
    dx1, dx2 = _adler_growth(x1, x2, c12, c21, params, cc_x1=False, cc_x2=False)
    return np.array([dx1, dx2], dtype=float)


def adler_field_cc(t: float, y: Sequence[float], params: AdlerParams) -> NDArray[np.float64]:
    """``fCC`` from Fig 2C — contact inhibition on *both* cells."""
    x1, x2 = float(y[0]), float(y[1])
    c12, c21 = solve_qss(x1, x2, params)
    dx1, dx2 = _adler_growth(x1, x2, c12, c21, params, cc_x1=True, cc_x2=True)
    return np.array([dx1, dx2], dtype=float)


def adler_full_dae_rhs(t: float, y: Sequence[float], params: AdlerParams,
                       tau: float = 1e-3) -> NDArray[np.float64]:
    """Adler 4-state DAE: ``y = (c12, c21, x1, x2)``.

    The two algebraic c-equations are replaced by fast ODEs
    ``dc/dt = (c_qss − c) / τ`` with τ ≪ 1. For τ → 0 this reproduces the
    pure QSS; with τ = 1e-3 the integrator picks it up cleanly without
    needing mass-matrix support. Used by Fig S1 (full DAE timecourse plot)
    and by anyone who wants c12(t), c21(t) trajectories.
    """
    c12, c21, x1, x2 = (float(y[0]), float(y[1]), float(y[2]), float(y[3]))
    # Target QSS values given current x1, x2:
    R1 = x2 * _feedback_factor(c12, params.omega) + params.beta11 * x1
    R2 = params.beta12 * x1 * _feedback_factor(c21, params.theta)
    # Algebraic constraint residuals (not directly used — we want trajectories
    # to relax to the joint root). Solve quadratics for instantaneous target:
    c21_star = positive_root(1.0 + params.alpha21 * x1 - R1, max(R1, 0.0))
    c12_star = positive_root(1.0 + params.alpha12 * x2 - R2, max(R2, 0.0))

    dc12 = (c12_star - c12) / tau
    dc21 = (c21_star - c21) / tau

    dx1, dx2 = _adler_growth(x1, x2, c12, c21, params, cc_x1=True, cc_x2=False)
    return np.array([dc12, dc21, dx1, dx2], dtype=float)


def vector_field_grid(
    x1_grid: NDArray[np.float64],
    x2_grid: NDArray[np.float64],
    params: AdlerParams,
    *,
    cc_x1: bool = True,
    cc_x2: bool = False,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Compute ``(dx1, dx2)`` on a 2-D grid for streamplot.

    Loops in Python; sub-second for typical 50×50 grids. The output arrays
    have the same shape as the inputs.
    """
    flat1 = np.ravel(x1_grid)
    flat2 = np.ravel(x2_grid)
    out1 = np.empty_like(flat1)
    out2 = np.empty_like(flat1)
    for i, (a, b) in enumerate(zip(flat1, flat2)):
        c12, c21 = solve_qss(float(a), float(b), params)
        out1[i], out2[i] = _adler_growth(float(a), float(b), c12, c21,
                                          params, cc_x1=cc_x1, cc_x2=cc_x2)
    return out1.reshape(x1_grid.shape), out2.reshape(x2_grid.shape)

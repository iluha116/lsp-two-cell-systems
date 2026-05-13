"""Quasi-steady-state solver for the bound complexes c12, c21.

The Mathematica `f` uses ``NSolve`` on a 2-variable algebraic system and
takes the *last* solution (``sol[[-1]]``). Numerically this is most stable as
fixed-point iteration on the equivalent map

    c21  ←  positive root of   c21² + (1 + α21·x1 − R1)·c21 − R1 = 0
            with R1 = x2·[1 + ω·c12/(1+c12) − ½ω(1+ω)] + β11·x1
    c12  ←  positive root of   c12² + (1 + α12·x2 − R2)·c12 − R2 = 0
            with R2 = β12·x1·[1 + θ·c21/(1+c21) − ½θ(1+θ)]

For each substep the right-hand side is fixed, so each subproblem reduces to
a single quadratic with one non-negative root (R≥0 ⇒ the roots have opposite
signs and we take the ``+`` branch).

The map is a contraction in the regime relevant to the Adler/Zhou figures,
so plain Picard iteration converges in ~10–30 steps to ``rtol`` ~ 1e-10.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from .params import AdlerParams


def positive_root(b: float, c: float) -> float:
    """Positive root of y² + b·y − c = 0 for c ≥ 0.

    Uses the discriminant-stable form y = 2c / (sqrt(b² + 4c) + b)
    when b > 0 to avoid catastrophic cancellation; otherwise standard formula.
    """
    if c <= 0.0:
        return 0.0

    disc = np.sqrt(b * b + 4.0 * c)

    if b <= 0.0:
        # Standard formula is safe when b is negative
        return 0.5 * (-b + disc)
    else:
        # Conjugate formula is safe when b is positive
        # Notice the PLUS sign in the denominator
        return 2.0 * c / (disc + b)


def _feedback_factor(c: float, exponent: float) -> float:
    """Compute ``1 + e·c/(1+c) − ½e(1+e)`` — the Adler cooperativity term."""
    return 1.0 + exponent * c / (1.0 + c) - 0.5 * exponent * (1.0 + exponent)


def solve_qss(
    x1: float,
    x2: float,
    params: AdlerParams,
    *,
    c12_init: float = 1.0,
    c21_init: float = 1.0,
    tol: float = 1e-10,
    max_iter: int = 200,
) -> tuple[float, float]:
    """Solve the QSS system for ``(c12, c21)`` at the operating point ``(x1, x2)``.

    Returns ``(c12, c21)``. Both are guaranteed ≥ 0. Raises
    :class:`RuntimeError` if Picard iteration fails to converge — that
    indicates the model is outside its physical regime (negative populations,
    nonsense parameters) and the caller should investigate.
    """
    if x1 < 0.0 or x2 < 0.0:
        # Outside the physical orthant. Return clamped zero — callers using
        # this for streamplot grids may pass slightly negative grid coords.
        x1 = max(x1, 0.0)
        x2 = max(x2, 0.0)

    c12 = c12_init
    c21 = c21_init
    omega = params.omega
    theta = params.theta
    a12 = params.alpha12
    a21 = params.alpha21
    b11 = params.beta11
    b12 = params.beta12

    for _ in range(max_iter):
        c12_prev, c21_prev = c12, c21

        R1 = x2 * _feedback_factor(c12, omega) + b11 * x1
        c21 = positive_root(b=1.0 + a21 * x1 - R1, c=max(R1, 0.0))

        R2 = b12 * x1 * _feedback_factor(c21, theta)
        c12 = positive_root(b=1.0 + a12 * x2 - R2, c=max(R2, 0.0))

        if (abs(c12 - c12_prev) < tol * (1.0 + abs(c12))
                and abs(c21 - c21_prev) < tol * (1.0 + abs(c21))):
            return c12, c21

    raise RuntimeError(
        f"QSS Picard iteration failed to converge at x1={x1}, x2={x2}, "
        f"params={params}"
    )


def solve_qss_grid(
    x1_grid: NDArray[np.float64],
    x2_grid: NDArray[np.float64],
    params: AdlerParams,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Vectorised wrapper around :func:`solve_qss` over a 2-D grid.

    ``x1_grid`` and ``x2_grid`` must be broadcast-compatible (typically
    output of ``np.meshgrid``). Returns ``(c12_arr, c21_arr)`` shaped like
    the inputs. Loops in Python — for the ~50×50 grids used in StreamPlot
    this is plenty fast (sub-second).
    """
    flat1 = np.ravel(x1_grid)
    flat2 = np.ravel(x2_grid)
    c12_out = np.empty_like(flat1)
    c21_out = np.empty_like(flat1)
    for i, (a, b) in enumerate(zip(flat1, flat2)):
        c12_out[i], c21_out[i] = solve_qss(float(a), float(b), params)
    return c12_out.reshape(x1_grid.shape), c21_out.reshape(x1_grid.shape)

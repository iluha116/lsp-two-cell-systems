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


def feedback_factor(c: float, exponent: float) -> float:
    """Compute ``1 + e·c/(1+c) − ½e(1+e)`` — the Adler cooperativity term."""
    return 1.0 + exponent * c / (1.0 + c) - 0.5 * exponent * (1.0 + exponent)

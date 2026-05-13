"""Multi-cell extensions of the Adler circuit.

- :func:`three_cell_chain_rhs` — Fig 4C ``sol31``: chain x1 → x2 ← x3 where
  x2's growth uses the logical-AND product rule
  ``c12·c32 / [(1+c12)(1+c32)]``.

- :func:`four_cell_rhs` — Fig 4E ``sol4``: 4-cell topology with a fourth cell
  x4 supplying a survival factor through ``c4`` to all of x1, x2, x3.

Both use the same Picard-iteration QSS strategy as the 2-cell case, scaled
up to the relevant complexes.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np
from numpy.typing import NDArray

from .params import NCellParams
from .qss import positive_root


def _qss_pair(x_from: float, x_to: float, beta_secrete: float, alpha_consume: float,
              add: float = 0.0, max_iter: int = 200, tol: float = 1e-10) -> float:
    """Solve ``c + α·c·x_to/(1+c) = β·x_from + add`` for non-negative ``c``.

    Single quadratic: ``c² + (1 + α·x_to − R)·c − R = 0`` with R = β·x_from + add.
    """
    R = beta_secrete * x_from + add
    if R < 0.0:
        R = 0.0
    return positive_root(b=1.0 + alpha_consume * x_to - R, c=R)


def three_cell_chain_rhs(t: float, y: Sequence[float], params: NCellParams) -> NDArray[np.float64]:
    """3-cell chain (Fig 4C). State ``y = (x1, x2, x3)``.

    Equations (mu = 1 typical, all lams uniform 10 in Fig 4C):

        c12 from x1 → x2 (binding constant α12, secretion β12)
        c21 from x2 → x1 (β·11 here is the autocrine of x1 on c21; in Fig 4C
                          β11 = 5 is used as the autocrine term)
        c23 from x3 → x2
        c32 from x2 → x3

        dx1/dt = x1 · (λ1 · c21/(1+c21) · (1−x1) − 1)
        dx2/dt = μ · x2 · (λ2 · c12/(1+c12) · c32/(1+c32) − 1)   ← AND of two signals
        dx3/dt = x3 · (λ3 · c23/(1+c23) · (1−x3) − 1)
    """
    x1, x2, x3 = (float(y[0]), float(y[1]), float(y[2]))
    b = params.betas
    a = params.alphas
    lam = params.lams

    c12 = _qss_pair(x1, x2, b["12"], a["12"])
    c21 = _qss_pair(x2, x1, 1.0, a["21"], add=b["11"] * x1)  # autocrine on c21
    c23 = _qss_pair(x3, x2, b["23"], a["23"])
    c32 = _qss_pair(x2, x3, b["32"], a["32"])

    dx1 = x1 * (lam["1"] * c21 / (1.0 + c21) * (1.0 - x1) - 1.0)
    dx2 = params.mu * x2 * (
        lam["2"] * (c12 / (1.0 + c12)) * (c32 / (1.0 + c32)) - 1.0
    )
    dx3 = x3 * (lam["3"] * c23 / (1.0 + c23) * (1.0 - x3) - 1.0)

    return np.array([dx1, dx2, dx3], dtype=float)


def four_cell_rhs(t: float, y: Sequence[float], params: NCellParams) -> NDArray[np.float64]:
    """4-cell topology (Fig 4E). State ``y = (x1, x2, x3, x4)``.

    Adds a permanent-cell reservoir x4 whose complex c4 multiplies the growth
    of x1, x2, x3 (everyone needs the survival factor). x4 itself is
    auto-secreting and consumed by x2.
    """
    x1, x2, x3, x4 = (float(y[0]), float(y[1]), float(y[2]), float(y[3]))
    b = params.betas
    a = params.alphas
    lam = params.lams

    c12 = _qss_pair(x1, x2, b["12"], a["12"])
    c21 = _qss_pair(x2, x1, 1.0, a["21"], add=b["11"] * x1)
    c23 = _qss_pair(x3, x2, b["23"], a["23"])
    c32 = _qss_pair(x2, x3, b["32"], a["32"])
    # x4 → all via c4: secretion β44 (autocrine), consumed by x2 (α42)
    c4 = _qss_pair(x4, x2, b["44"], a["42"], add=b["24"] * x2)

    survival = c4 / (1.0 + c4)

    dx1 = x1 * (lam["1"] * c21 / (1.0 + c21) * (1.0 - x1) * survival - 1.0)
    dx2 = params.mu * x2 * (
        lam["2"] * (c12 / (1.0 + c12)) * (c32 / (1.0 + c32)) * survival - 1.0
    )
    dx3 = x3 * (lam["3"] * c23 / (1.0 + c23) * (1.0 - x3) * survival - 1.0)
    dx4 = x4 * (lam["4"] * survival - 1.0)

    return np.array([dx1, dx2, dx3, dx4], dtype=float)

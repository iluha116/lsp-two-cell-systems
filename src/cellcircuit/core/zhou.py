"""Zhou et al. 2018 (Cell) dimensional macrophage-fibroblast circuit.

Translates the Mathematica helpers ``model`` (Fig 5D-E and S5A-D) and
``model2`` (Fig 5F) from ``Figures of Zhou et al Cell 2018.nb``.

Unlike the Adler dimensionless skeleton, here the complexes ``c12`` and
``c21`` are *dynamical* state variables (not QSS-reduced). The state vector
is ``y = (c12, c21, x1, x2)``.

Cell-type assignment (per notebook, see Fig 5E ``dataFib`` fit):
    x1 = fibroblast (PDGF producer, CSF1 consumer)
    x2 = macrophage (CSF1 producer, PDGF consumer)
"""

from __future__ import annotations

from typing import Sequence

import numpy as np
from numpy.typing import NDArray

from .params import ZhouParams


def zhou_field(t: float, y: Sequence[float], params: ZhouParams) -> NDArray[np.float64]:
    """``model`` from Fig 5D / S5A-D. 4-state ODE.

    Equations (verbatim from notebook):

        dc12/dt = −γ·c12 + β12·x1 − α12·c12·x2 / (k12 + c12)
        dc21/dt = −γ·c21 − α21·c21·x1 / (k21 + c21)
                  + β21·(1 − c12/(k12+c12))·x2 + β11·x1
        dx1/dt  = x1 · [ −μ1 + λ1·c21·(1 − x1/k) / (k21 + c21) ]
        dx2/dt  = x2 · [ −μ2 + λ2·c12 / (k12 + c12) ]
    """
    c12, c21, x1, x2 = (float(y[0]), float(y[1]), float(y[2]), float(y[3]))

    sat12 = c12 / (params.k12 + c12) if (params.k12 + c12) > 0.0 else 0.0
    sat21 = c21 / (params.k21 + c21) if (params.k21 + c21) > 0.0 else 0.0

    dc12 = (-params.gamma * c12
            + params.beta12 * x1
            - params.alpha12 * c12 * x2 / (params.k12 + c12))
    dc21 = (-params.gamma * c21
            - params.alpha21 * c21 * x1 / (params.k21 + c21)
            + params.beta21 * (1.0 - sat12) * x2
            + params.beta11 * x1)
    dx1 = x1 * (-params.mu1
                + params.lam1 * c21 * (1.0 - x1 / params.k) / (params.k21 + c21))
    dx2 = x2 * (-params.mu2 + params.lam2 * sat12)
    return np.array([dc12, dc21, dx1, dx2], dtype=float)


def zhou_field_model2(t: float, y: Sequence[float], params: ZhouParams) -> NDArray[np.float64]:
    """``model2`` from Fig 5F: adds mutual inhibition (1 − c21/(k21+c21)) to
    the β12 production of c12. Everything else identical to ``zhou_field``.
    """
    c12, c21, x1, x2 = (float(y[0]), float(y[1]), float(y[2]), float(y[3]))

    sat12 = c12 / (params.k12 + c12) if (params.k12 + c12) > 0.0 else 0.0
    sat21 = c21 / (params.k21 + c21) if (params.k21 + c21) > 0.0 else 0.0

    dc12 = (-params.gamma * c12
            + params.beta12 * (1.0 - sat21) * x1
            - params.alpha12 * c12 * x2 / (params.k12 + c12))
    dc21 = (-params.gamma * c21
            - params.alpha21 * c21 * x1 / (params.k21 + c21)
            + params.beta21 * (1.0 - sat12) * x2
            + params.beta11 * x1)
    dx1 = x1 * (-params.mu1
                + params.lam1 * c21 * (1.0 - x1 / params.k) / (params.k21 + c21))
    dx2 = x2 * (-params.mu2 + params.lam2 * sat12)
    return np.array([dc12, dc21, dx1, dx2], dtype=float)


def contact_correction(x1: float, x2: float, sigma: float = 1e5) -> float:
    """Gaussian-saturation cell-cell contact factor used in Fig 5E / S5A.

    Returns ``1 − exp(−(x1·x2 + (1−sign(x1))·x2² + (1−sign(x2))·x1²) / σ²)``.
    Acts as a normalisation when one or both populations are zero.
    """
    sgn1 = 1.0 if x1 > 0 else 0.0
    sgn2 = 1.0 if x2 > 0 else 0.0
    num = x1 * x2 + (1.0 - sgn1) * x2 * x2 + (1.0 - sgn2) * x1 * x1
    return 1.0 - float(np.exp(-num / (sigma * sigma)))

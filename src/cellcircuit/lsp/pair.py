"""PairCircuit: assembles two CellType strategies into a 2-cell ODE.

The QSS skeleton for the complexes ``c12, c21`` is Adler's, with one
generalisation: secretion terms are sourced from each cell's
:meth:`CellType.secretion` hook rather than hard-coded as linear ``β·x``.
This lets you wire a Permanent cell that doesn't secrete, or a Labile cell
with a saturating secretion, without touching the QSS solver.

Concretely the QSS equations become:

    c21 + α21·c21·x1/(1+c21) = x2·F_ω(c12) + s11(x1)
    c12 + α12·c12·x2/(1+c12) = F_θ(c21)·s12(x1)

where ``F_e(c) = 1 + e·c/(1+c) − ½e(1+e)`` is the Adler feedback factor and
``s11``, ``s12`` come from the cells. With default linear secretion rates the
system reduces to the canonical Adler QSS exactly.

The ODE then reads:

    dx1/dt = cell1.rhs(x1, c21)
    dx2/dt = cell2.rhs(x2, c12)

which means the Labile/Stable/Permanent strategy decides everything about
how the cell uses the incoming signal.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Sequence

import numpy as np
from numpy.typing import NDArray

from ..core.params import AdlerParams, LLParams
from ..core.qss import positive_root, feedback_factor
from .cells import CellType


@dataclass
class PairCircuit:
    """A two-cell circuit with injected per-cell strategies.

    ``cell1`` plays the role of Adler's x1 (autocrine secretion on c21, cross-
    secretion on c12); ``cell2`` plays x2.

    The Adler-style ``params`` controls the *interaction* parameters
    (ω, θ, α12, α21, μ, plus default β scales used when cell secretion rates
    are exactly 1.0). Per-cell kinetic constants (λ, δ, K) live on the cell
    strategy objects themselves.
    """
    cell1: CellType
    cell2: CellType
    params: AdlerParams

    # --- QSS resolver ------------------------------------------------------

    def _resolve_qss(self, x1: float, x2: float,
                     *, tol: float = 1e-10, max_iter: int = 200) -> tuple[float, float]:
        x1 = max(x1, 0.0)
        x2 = max(x2, 0.0)
        p = self.params
        c12 = 1.0
        c21 = 1.0
        for _ in range(max_iter):
            c12_prev, c21_prev = c12, c21

            # c21 balance: x2 secretes onto c21 with the ω-modulated factor,
            # plus x1 has an autocrine term s11.
            s11 = self.cell1.secretion(x1, c21) * p.beta11
            R1 = x2 * feedback_factor(c12, p.omega) + s11
            c21 = positive_root(b=1.0 + p.alpha21 * x1 - R1, c=max(R1, 0.0))

            # c12 balance: x1 secretes onto c12 with the θ-modulated factor,
            # plus x2 has an autocrine term s22.
            s12 = self.cell1.secretion(x1, c12) * p.beta12
            s22 = self.cell2.secretion(x2, c12) * p.beta22
            R2 = feedback_factor(c21, p.theta) * s12 + s22
            c12 = positive_root(b=1.0 + p.alpha12 * x2 - R2, c=max(R2, 0.0))

            if (abs(c12 - c12_prev) < tol * (1.0 + abs(c12))
                    and abs(c21 - c21_prev) < tol * (1.0 + abs(c21))):
                return c12, c21
        raise RuntimeError(
            f"QSS iteration failed for PairCircuit({self.cell1.label}-"
            f"{self.cell2.label}) at x1={x1}, x2={x2}"
        )
    # --- scipy-compatible RHS ---------------------------------------------

    def rhs(self, t: float, y: Sequence[float], *_) -> NDArray[np.float64]:
        x1, x2 = float(y[0]), float(y[1])
        c12, c21 = self._resolve_qss(x1, x2)
        dx1 = self.cell1.rhs(x1, c21)
        dx2 = self.params.mu * self.cell2.rhs(x2, c12)
        return np.array([dx1, dx2], dtype=float)

    # --- Grid evaluation for streamplot -----------------------------------

    def field_on_grid(
        self,
        x1_grid: NDArray[np.float64],
        x2_grid: NDArray[np.float64],
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        flat1 = np.ravel(x1_grid)
        flat2 = np.ravel(x2_grid)
        out1 = np.empty_like(flat1)
        out2 = np.empty_like(flat1)
        for i, (a, b) in enumerate(zip(flat1, flat2)):
            d = self.rhs(0.0, (float(a), float(b)))
            out1[i] = d[0]
            out2[i] = d[1]
        return out1.reshape(x1_grid.shape), out2.reshape(x2_grid.shape)

    # --- Display ----------------------------------------------------------

    @property
    def label(self) -> str:
        return f"{self.cell1.label}-{self.cell2.label}"


class LLCircuit:
    def __init__(self, params: LLParams):
        self.params = params

    def _resolve_qss(self, x1: float, x2: float,
                     *, tol: float = 1e-10, max_iter: int = 200) -> tuple[float, float]:
        """Resolves the Quasi-Steady-State for the L-L topology."""
        x1 = max(x1, 0.0)
        x2 = max(x2, 0.0)
        p = self.params
        c12 = 1.0
        c21 = 1.0

        for _ in range(max_iter):
            c12_prev, c21_prev = c12, c21

            # --- C21 Balance ---
            # Total production of C21 by X2 (regulated by C12 via omega)
            R1 = p.beta21 * x2 * feedback_factor(c12, p.omega)

            # Total endocytosis sink for C21 (Stem cells + X1 cells)
            sink21 = p.alpha21_S + p.alpha21_X * x1

            c21 = positive_root(b=1.0 + sink21 - R1, c=max(R1, 0.0))

            # --- C12 Balance ---
            # Total production of C12 by X1 (regulated by C21 via theta)
            R2 = p.beta12 * x1 * feedback_factor(c21, p.theta)

            # Total endocytosis sink for C12 (Stem cells + X2 cells)
            sink12 = p.alpha12_S + p.alpha12_X * x2

            c12 = positive_root(b=1.0 + sink12 - R2, c=max(R2, 0.0))

            # Convergence check
            if (abs(c12 - c12_prev) < tol * (1.0 + abs(c12))
                    and abs(c21 - c21_prev) < tol * (1.0 + abs(c21))):
                return c12, c21

        raise RuntimeError(f"QSS iteration failed for LLCircuit at x1={x1}, x2={x2}")

    def rhs(self, t: float, state: tuple[float, float]) -> tuple[float, float]:
        """The differential equations for the ODE solver."""
        x1, x2 = state
        try:
            c12, c21 = self._resolve_qss(x1, x2)
        except RuntimeError:
            return float('nan'), float('nan')

        # Dimensionless growth equations (Stem pool S is baked into lam1/lam2 as 1.0)
        dx1 = self.params.lam1 * (c21 / (1.0 + c21)) - x1
        dx2 = self.params.mu * (self.params.lam2 * (c12 / (1.0 + c12)) - x2)

        return dx1, dx2

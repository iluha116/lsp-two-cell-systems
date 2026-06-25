"""PairCircuit: assembles two CellType strategies into a 2-cell ODE.

The QSS skeleton for the complexes ``c12, c21`` is Adler's, with one
generalisation: secretion terms are sourced from each cell's
:meth:`CellType.secretion` hook rather than hard-coded as linear ``β·x``.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
from typing import Callable, Sequence

import numpy as np
from numpy.typing import NDArray

from core.params import BaseParams, AdlerParams, LLParams, LLExtendedParams
from core.qss import positive_root, feedback_factor
from .cells import CellType, Labile, Stable, LabileExtended


@dataclass
class PairCircuit(ABC):
    """
    Abstract base class for all two-cell topological circuits.
    """
    cell1: CellType
    cell2: CellType
    params: BaseParams

    def __post_init__(self):
        # CRITICAL SYNCHRONIZATION:
        # Push the randomly sampled lam1/lam2 into the cell strategy objects
        # so the ODE solver actually uses the varied parameters!
        if hasattr(self.params, "lam1"):
            self.cell1.lam = self.params.lam1
        if hasattr(self.params, "lam2"):
            self.cell2.lam = self.params.lam2

    @abstractmethod
    def _resolve_qss(self, x1: float, x2: float, *, tol: float = 1e-10, max_iter: int = 200) -> tuple[float, float]:
        """Must be implemented by subclasses to define the steady-state cytokine concentrations."""
        pass

    def rhs(self, t: float, y: Sequence[float], *args) -> NDArray[np.float64]:
        """Generic ODE engine for all cell pairs."""
        x1, x2 = float(y[0]), float(y[1])

        try:
            c12, c21 = self._resolve_qss(x1, x2)
        except RuntimeError:
            # If QSS fails to converge, return NaNs so the plot/solver doesn't crash
            return np.array([float('nan'), float('nan')], dtype=float)

        # The mathematical logic is now completely delegated to the cell archetype
        dx1 = self.cell1.rhs(x1, c21)
        dx2 = self.params.mu * self.cell2.rhs(x2, c12)

        return np.array([dx1, dx2], dtype=float)

    @property
    def label(self) -> str:
        return f"{self.cell1.label}-{self.cell2.label}"

    def field_on_grid(
        self,
        x1_grid: NDArray[np.float64],
        x2_grid: NDArray[np.float64],
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """Generic method shared by all circuits to generate vector fields."""
        flat1 = np.ravel(x1_grid)
        flat2 = np.ravel(x2_grid)
        out1 = np.empty_like(flat1)
        out2 = np.empty_like(flat1)
        for i, (a, b) in enumerate(zip(flat1, flat2)):
            d = self.rhs(0.0, [float(a), float(b)])
            out1[i] = d[0]
            out2[i] = d[1]
        return out1.reshape(x1_grid.shape), out2.reshape(x2_grid.shape)


# ---------------------------------------------------------------------------
# 2. THE S-S CIRCUIT (Self-Renewing / Fibroblast-Macrophage)
# ---------------------------------------------------------------------------
@dataclass
class SSCircuit(PairCircuit):
    """The original Adler Fibroblast-Macrophage circuit."""
    cell1: Stable
    cell2: Stable
    params: AdlerParams

    def _resolve_qss(self, x1: float, x2: float, *, tol: float = 1e-10, max_iter: int = 200) -> tuple[float, float]:
        x1 = max(x1, 0.0)
        x2 = max(x2, 0.0)
        p = self.params
        c12 = 1.0
        c21 = 1.0

        for _ in range(max_iter):
            c12_prev, c21_prev = c12, c21

            s11 = self.cell1.secretion(x1, c21) * p.beta11
            R1 = x2 * feedback_factor(c12, p.omega) + s11
            c21 = positive_root(b=1.0 + p.alpha21 * x1 - R1, c=max(R1, 0.0))

            s12 = self.cell1.secretion(x1, c12) * p.beta12
            s22 = self.cell2.secretion(x2, c12) * p.beta22
            R2 = feedback_factor(c21, p.theta) * s12 + s22
            c12 = positive_root(b=1.0 + p.alpha12 * x2 - R2, c=max(R2, 0.0))

            if (abs(c12 - c12_prev) < tol * (1.0 + abs(c12))
                    and abs(c21 - c21_prev) < tol * (1.0 + abs(c21))):
                return c12, c21
        raise RuntimeError(f"QSS iteration failed for SSCircuit({self.label}) at x1={x1}, x2={x2}")


# ---------------------------------------------------------------------------
# 3. THE L-L CIRCUIT (Stem Cell Differentiation)
# ---------------------------------------------------------------------------
@dataclass
class LLCircuit(PairCircuit):
    """The Labile-Labile Stem Cell Circuit."""
    cell1: Labile
    cell2: Labile
    params: LLParams

    def _resolve_qss(self, x1: float, x2: float,
                     *, tol: float = 1e-10, max_iter: int = 200) -> tuple[float, float]:
        """Resolves the Quasi-Steady-State for the L-L topology.
        Note the structural differences:
        1. Cytokine sinks include Stem Cells (_S) and Differentiated Cells (_X).
        2. No autocrine production (beta11, beta22).
        """
        x1 = max(x1, 0.0)
        x2 = max(x2, 0.0)
        p = self.params
        c12 = 1.0
        c21 = 1.0

        for _ in range(max_iter):
            c12_prev, c21_prev = c12, c21

            # Cell 2 produces C21. Clearances: S and X1
            R1 = p.beta21 * x2 * feedback_factor(c12, p.omega)
            sink21 = p.alpha21_S + p.alpha21_X * x1
            c21 = positive_root(b=1.0 + sink21 - R1, c=max(R1, 0.0))

            # Cell 1 produces C12. Clearances: S and X2
            R2 = p.beta12 * x1 * feedback_factor(c21, p.theta)
            sink12 = p.alpha12_S + p.alpha12_X * x2
            c12 = positive_root(b=1.0 + sink12 - R2, c=max(R2, 0.0))

            if (abs(c12 - c12_prev) < tol * (1.0 + abs(c12))
                    and abs(c21 - c21_prev) < tol * (1.0 + abs(c21))):
                return c12, c21

        raise RuntimeError(f"QSS iteration failed for LLCircuit at x1={x1}, x2={x2}")



@dataclass
class LLCircuitExtended(LLCircuit):
    """The Labile-Labile Stem Cell Circuit."""
    cell1: LabileExtended
    cell2: LabileExtended
    params: LLExtendedParams

    # 1. Update the base class __post_init__ to sync the new epsilon parameters
    def __post_init__(self):
        assert (hasattr(self.params, "epsilon1") and hasattr(self.cell1, "epsilon")
                and hasattr(self.params, "epsilon2") and hasattr(self.cell2, "epsilon")
                and hasattr(self.params, "lam1") and hasattr(self.params, "lam2")
                )
        self.cell1.lam = self.params.lam1
        self.cell2.lam = self.params.lam2

        # Sync the new epsilon differentiation signs
        self.cell1.epsilon = self.params.epsilon1
        self.cell2.epsilon = self.params.epsilon2

    # 2. Update the LLCircuit QSS solver
    def _resolve_qss(self, x1: float, x2: float,
                     *, tol: float = 1e-10, max_iter: int = 200) -> tuple[float, float]:
        x1 = max(x1, 0.0)
        x2 = max(x2, 0.0)
        p = self.params
        c12 = 1.0
        c21 = 1.0

        for _ in range(max_iter):
            c12_prev, c21_prev = c12, c21

            # Cell 2 produces C21 (cross). Cell 1 produces C21 (autocrine).
            R1 = p.beta21 * x2 * feedback_factor(c12, p.omega) + p.beta11 * x1
            sink21 = p.alpha21_S + p.alpha21_X * x1
            c21 = positive_root(b=1.0 + sink21 - R1, c=max(R1, 0.0))

            # Cell 1 produces C12 (cross). Cell 2 produces C12 (autocrine).
            R2 = p.beta12 * x1 * feedback_factor(c21, p.theta) + p.beta22 * x2
            sink12 = p.alpha12_S + p.alpha12_X * x2
            c12 = positive_root(b=1.0 + sink12 - R2, c=max(R2, 0.0))

            if (abs(c12 - c12_prev) < tol * (1.0 + abs(c12))
                    and abs(c21 - c21_prev) < tol * (1.0 + abs(c21))):
                return c12, c21

        raise RuntimeError(f"QSS iteration failed for LLCircuit at x1={x1}, x2={x2}")
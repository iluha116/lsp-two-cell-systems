"""Cell-type strategies: Labile, Stable, Permanent.

The three archetypes correspond to canonical homeostatic strategies:

- **Stable (S)** — Self-renewing (Fibroblast-like).
  Proliferates via compound interest, limited by carrying capacity.
      dx/dt = x * (lam * c/(1+c) * (1 − x/K) − delta)

- **Labile (L)** — Differentiating (Stem/progenitor-like).
  Inflow from a constant stem pool, no self-multiplication, leaky bucket turnover.
      dx/dt = lam * c/(1+c) − delta * x
"""

from __future__ import annotations
from dataclasses import dataclass, field
from typing import Protocol

from core.qss import feedback_factor


class CellType(Protocol):
    """Strategy protocol for a single cell archetype within a 2-cell pair."""
    label: str
    lam: float
    delta: float
    secretion_rate: float

    def rhs(self, x: float, c_in: float) -> float: ...
    def secretion(self, x: float, c_self: float) -> float: ...


@dataclass
class Stable:
    """Stable cell — Self-renewing, limited by carrying capacity."""
    lam: float = 3.7
    delta: float = 1.0  # Baseline dimensionless death rate
    carrying: float = 1.0
    secretion_rate: float = 1.0
    label: str = field(default="S", init=False)

    def rhs(self, x: float, c_in: float) -> float:
        """Compound interest growth: x * (Growth - Death)"""
        growth = self.lam * (c_in / (1.0 + c_in)) * (1.0 - x / self.carrying)
        return x * (growth - self.delta)

    def secretion(self, x: float, c_self: float) -> float:
        return self.secretion_rate * x


@dataclass
class Labile:
    """Labile cell — Differentiating from a stem pool."""
    lam: float = 3.7  # The 'S' stem pool constant is baked into this rate
    delta: float = 1.0
    carrying: float = 1.0 # Kept for signature compatibility, though not used in RHS
    secretion_rate: float = 1.0
    label: str = field(default="L", init=False)

    def rhs(self, x: float, c_in: float) -> float:
        """Leaky bucket growth: Inflow(c) - Outflow(x)"""
        differentiation_inflow = self.lam * (c_in / (1.0 + c_in))
        return differentiation_inflow - (self.delta * x)

    def secretion(self, x: float, c_self: float) -> float:
        return self.secretion_rate * x

@dataclass
class LabileExtended(Labile):
    """Labile cell — Differentiating from a stem pool, but with option to be also inhibited by citokines"""
    epsilon: float = 1.0
    label: str = field(default="L-EXTENDED", init=False)

    def rhs(self, x: float, c_in: float) -> float:
        """Leaky bucket growth: Inflow(c) - Outflow(x)"""
        # We replace the hardcoded c_in / (1.0 + c_in) with Adler's F function!
        differentiation_inflow = self.lam * feedback_factor(c_in, self.epsilon)
        return differentiation_inflow - (self.delta * x)


@dataclass
class Permanent:
    """Permanent (post-mitotic) cell — no proliferation."""
    delta_max: float = 1.0
    K_surv: float = 1.0
    secretion_rate: float = 1.0
    label: str = field(default="P", init=False)

    def rhs(self, x: float, c_in: float) -> float:
        """Only dies, survival factor slows the death rate."""
        survival_lack = self.K_surv / (self.K_surv + c_in)
        return -self.delta_max * survival_lack * x

    def secretion(self, x: float, c_self: float) -> float:
        return self.secretion_rate * x
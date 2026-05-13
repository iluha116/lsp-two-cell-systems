"""Cell-type strategies: Labile, Stable, Permanent.

Each strategy returns ``dx/dt`` for *one* cell given:

  - its own density ``x``,
  - the bound complex ``c_in`` that signals this cell (i.e. the complex *consumed*
    by it — for cell-1 in the Adler convention that's ``c21``, for cell-2 it's
    ``c12``),
  - a per-instance kinetics record exposing the rate constants this archetype
    cares about.

The three archetypes correspond to canonical homeostatic strategies:

- **Labile (L)** — stem/progenitor-like with high turnover. Logistic
  proliferation driven by signal saturation, balanced against a relatively
  high constant death/differentiation rate ``delta``::

      dx/dt = lam * c/(1+c) * (1 − x/K) * x  −  delta * x

  When ``delta > 1`` the cell is constitutively losing mass and needs strong
  signal to persist; default ``delta = 1.5``.

- **Stable (S)** — quiescent until signalled, carrying-capacity limited.
  Matches Adler x1 exactly when ``delta = 1`` and ``K = 1``::

      dx/dt = x * ( lam * c/(1+c) * (1 − x/K) − delta )

- **Permanent (P)** — post-mitotic; cannot proliferate. Cell death rate is
  modulated by survival-factor availability. As ``c → ∞`` death vanishes;
  as ``c → 0`` death approaches its maximum ``delta_max``::

      dx/dt = − delta_max * (1 − c/(c + K_surv)) * x
            = − delta_max * K_surv / (K_surv + c) * x

  No proliferation term: the only way ``x`` increases in a P-containing
  circuit is through the initial condition.

All three strategies share a ``secretion(x, c_self)`` hook that returns the
ligand secretion rate from this cell into the OTHER cell's complex. Defaults
match the Adler β notation; override per-cell if you want a non-secreting
permanent population, for example.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Protocol


class CellType(Protocol):
    """Strategy protocol for a single cell archetype within a 2-cell pair.

    Implementations must provide:

    - ``label``: short identifier ("L" | "S" | "P") for display.
    - ``rhs(x, c_in)``: returns ``dx/dt`` given own density and incoming signal.
    - ``secretion(x, c_self)``: returns the ligand secretion rate this cell
       contributes to the OTHER cell's complex. The Adler default is
       proportional to ``x`` (linear secretion); permanent cells can override.

    Strategies are *plain dataclasses* — instantiate with kinetic constants,
    pass into :class:`cellcircuit.lsp.PairCircuit`.
    """
    label: str

    def rhs(self, x: float, c_in: float) -> float: ...
    def secretion(self, x: float, c_self: float) -> float: ...


@dataclass
class Labile:
    """Labile (stem/progenitor) cell — logistic growth + high turnover.

    Parameters:
        lam:        max signal-driven growth rate
        delta:      basal turnover/differentiation rate (>1 for net loss
                    in the absence of signal)
        carrying:   self-carrying-capacity (1 for normalized x ∈ [0, 1])
        secretion_rate: linear secretion coefficient β
    """
    lam: float = 3.7
    delta: float = 1.5
    carrying: float = 1.0
    secretion_rate: float = 1.0
    label: str = field(default="L", init=False)

    def rhs(self, x: float, c_in: float) -> float:
        growth = self.lam * c_in / (1.0 + c_in) * (1.0 - x / self.carrying)
        return x * (growth - self.delta)

    def secretion(self, x: float, c_self: float) -> float:
        return self.secretion_rate * x


@dataclass
class Stable:
    """Stable (quiescent-until-signaled) cell — Adler x1 default.

    With ``delta = 1`` and ``carrying = 1`` this is *exactly* the x1 RHS from
    Adler Fig 1E::

        dx/dt = x * (lam * c/(1+c) * (1 - x) - 1)
    """
    lam: float = 3.7
    delta: float = 1.0
    carrying: float = 1.0
    secretion_rate: float = 1.0
    label: str = field(default="S", init=False)

    def rhs(self, x: float, c_in: float) -> float:
        growth = self.lam * c_in / (1.0 + c_in) * (1.0 - x / self.carrying)
        return x * (growth - self.delta)

    def secretion(self, x: float, c_self: float) -> float:
        return self.secretion_rate * x


@dataclass
class Permanent:
    """Permanent (post-mitotic) cell — no proliferation, survival-factor dependent death.

    Parameters:
        delta_max:  death rate in the complete absence of survival signal
        K_surv:     half-saturation of the survival response — when c_in = K_surv
                    death rate is delta_max / 2
        secretion_rate: linear secretion coefficient (some permanent
                    populations still secrete, e.g. neurons signalling glia)
    """
    delta_max: float = 1.0
    K_surv: float = 1.0
    secretion_rate: float = 1.0
    label: str = field(default="P", init=False)

    def rhs(self, x: float, c_in: float) -> float:
        survival_lack = self.K_surv / (self.K_surv + c_in)
        return -self.delta_max * survival_lack * x

    def secretion(self, x: float, c_self: float) -> float:
        return self.secretion_rate * x

"""Parameter dataclasses for the two-cell and multi-cell circuits.

These are plain ``frozen=False`` dataclasses (so callers can tweak fields in
loops without paying the dataclasses.replace cost), but they're hashable on
their id and trivially serialisable via :meth:`asdict`.

The Adler-style parameter ordering mirrors the Mathematica notebook:
``{ω, θ, α21, α12, β12, β11, μ, λ1, λ2}``. The dimensional Zhou model has
its own ordering with explicit Michaelis constants and a carrying capacity.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict, field
from typing import Mapping


@dataclass
class AdlerParams:
    """Dimensionless two-cell circuit (Adler et al.).

    Canonical values (Fig 1E, S1, Zhou Fig 5B): ω=-1, θ=0, α21=10, α12=1,
    β12=3.4, β11=6.8, μ=1, λ1=3.7, λ2=2.2.

    Variables:
        omega, theta:   feedback exponents in {-1, 0, 1}; sign chosen to model
                        Michaelis-suppression (ω=-1) or no feedback (0).
        alpha12, alpha21: cross-binding constants (consumption of the
                          complex by the receiving cell).
        beta11, beta12: secretion: x1's autocrine on c21, x1's heterocrine on c12.
        mu:             timescale ratio (dx2/dt is multiplied by μ).
        lam1, lam2:     growth-rate coefficients on x1, x2.
    """

    omega: float = -1.0
    theta: float = 0.0
    alpha21: float = 10.0
    alpha12: float = 1.0
    beta12: float = 3.4
    beta11: float = 6.8
    mu: float = 1.0
    lam1: float = 3.7
    lam2: float = 2.2

    def as_tuple(self) -> tuple[float, ...]:
        return (
            self.omega, self.theta, self.alpha21, self.alpha12,
            self.beta12, self.beta11, self.mu, self.lam1, self.lam2,
        )

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_mapping(cls, m: Mapping[str, float]) -> "AdlerParams":
        return cls(**{k: float(v) for k, v in m.items()})


@dataclass
class ZhouParams:
    """Dimensional macrophage–fibroblast circuit (Zhou et al. 2018, Fig 5D-F).

    Defaults reproduce Fig 5D (the steady-state fit). Carrying capacity ``k``
    is on x1 only (matching the notebook). Note ``k12`` and ``k21`` are
    Michaelis constants on the corresponding *complexes*, not on x1/x2.
    """

    beta11: float = 350_000.0
    beta12: float = 675_000.0
    beta21: float = 100_000.0
    alpha12: float = 1.359e6
    alpha21: float = 730_000.0
    gamma: float = 2.0           # complex degradation rate
    k12: float = 1.76e7
    k21: float = 2.28e7
    k: float = 1.0e6             # carrying capacity for x1
    lam1: float = 0.9
    lam2: float = 0.8
    mu1: float = 0.3             # x1 turnover
    mu2: float = 0.3             # x2 turnover

    def as_tuple(self) -> tuple[float, ...]:
        return (
            self.beta11, self.beta12, self.beta21, self.alpha12, self.alpha21,
            self.gamma, self.k12, self.k21, self.k,
            self.lam1, self.lam2, self.mu1, self.mu2,
        )


@dataclass
class NCellParams:
    """Parameter set for the Adler 3-cell chain (Fig 4C) and 4-cell extension
    (Fig 4E). Stored as dicts because dimensionality varies.

    Use :meth:`adler_chain` to get the Fig 4C defaults and :meth:`adler_four`
    for Fig 4E.
    """

    betas: dict = field(default_factory=dict)   # {"12": ..., "11": ..., "23": ..., "32": ...}
    alphas: dict = field(default_factory=dict)  # {"12": ..., "21": ..., "23": ..., "32": ..., possibly "24"}
    lams: dict = field(default_factory=dict)    # {"1": ..., "2": ..., "3": ..., possibly "4"}
    mu: float = 1.0

    @classmethod
    def adler_chain(cls) -> "NCellParams":
        return cls(
            betas={"12": 10.0, "11": 5.0, "23": 10.0, "32": 10.0},
            alphas={"12": 10.0, "21": 10.0, "23": 10.0, "32": 10.0},
            lams={"1": 10.0, "2": 10.0, "3": 10.0},
            mu=1.0,
        )

    @classmethod
    def adler_four(cls) -> "NCellParams":
        return cls(
            betas={"12": 10.0, "11": 5.0, "23": 10.0, "32": 10.0,
                   "24": 10.0, "44": 10.0},
            alphas={"12": 10.0, "21": 10.0, "23": 10.0, "32": 10.0,
                    "24": 10.0, "42": 10.0},
            lams={"1": 10.0, "2": 10.0, "3": 10.0, "4": 10.0},
            mu=1.0,
        )

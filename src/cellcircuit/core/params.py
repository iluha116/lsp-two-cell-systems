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
import numpy as np

from dataclasses import dataclass, asdict, astuple
from typing import Mapping, TypeVar, Type, Any

# Type variable to allow from_mapping to know which subclass it is returning
T = TypeVar('T', bound='BaseParams')


@dataclass
class BaseParams:
    """Generic base class for all circuit parameter sets."""

    def as_tuple(self) -> tuple[float, ...]:
        """Automatically returns a tuple of all fields in the order they are defined."""
        return astuple(self)

    def to_dict(self) -> dict[str, Any]:
        """Automatically converts the dataclass to a dictionary."""
        return asdict(self)

    @classmethod
    def from_mapping(cls: Type[T], m: Mapping[str, float | str]) -> T:
        """Instantiates the specific parameter class from a dictionary mapping."""
        return cls(**{k: float(v) for k, v in m.items()})


@dataclass
class AdlerParams(BaseParams):
    """Dimensionless two-cell circuit (Adler et al.).

    Canonical values (Fig 1E, S1, Zhou Fig 5B): ω=-1, θ=0, α21=10, α12=1,
    β12=3.4, β11=6.8, β22=0, μ=1, λ1=3.7, λ2=2.2.
    """
    omega: float = -1.0
    theta: float = 0.0
    alpha21: float = 10.0
    alpha12: float = 1.0
    beta12: float = 3.4
    beta11: float = 6.8
    beta22: float = 6.8
    mu: float = 1.0
    lam1: float = 3.7
    lam2: float = 2.2


@dataclass
class LLParams(BaseParams):
    """Dimensionless parameters for the Labile-Labile Stem Cell Circuit."""
    omega: float = -1.0
    theta: float = -1.0

    # Secretion rates
    beta12: float = 5.0
    beta21: float = 5.0

    # Endocytosis by the Stem Cell pool (S)
    alpha12_S: float = 1.0
    alpha21_S: float = 1.0

    # Endocytosis by the Differentiated cells (X1, X2)
    alpha12_X: float = 10.0
    alpha21_X: float = 10.0

    # Growth and timescales
    mu: float = 1.0
    lam1: float = 4.0
    lam2: float = 4.0

class LLExtendedParams(LLParams):
    """Dimensionless parameters for the Labile-Labile Stem Cell Circuit."""
    epsilon1: float = 1.0  # +1 (Induces S->X1) or -1 (Represses S->X1)
    epsilon2: float = 1.0  # +1 (Induces S->X2) or -1 (Represses S->X2)

    beta11: float = 0.0  # Autocrine for X1
    beta22: float = 0.0  # Autocrine for X2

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


def zhou_to_adler(z: ZhouParams) -> AdlerParams:
    """
    Converts dimensional Zhou parameters into dimensionless Adler parameters
    using the dimensional analysis from Adler et al. Methods (Eqs 16-19).
    """
    return AdlerParams(
        omega=-1.0,  # cross-inhibition is active
        theta=0.0,  # no cross-inhibition on C12

        # Scaling proliferation and time
        mu=z.mu2 / z.mu1,
        lam1=z.lam1 / z.mu1,
        lam2=z.lam2 / z.mu2,

        # Scaling secretion (beta)
        beta12=(z.beta12 * z.k) / (z.gamma * z.k12),
        beta11=(z.beta11 * z.k) / (z.gamma * z.k21),

        # Scaling endocytosis (alpha)
        alpha12=(z.alpha12 * z.k21) / (z.beta21 * z.k12),
        alpha21=(z.alpha21 * z.k) / (z.gamma * z.k21),
    )


def scale_adler_to_zhou_coords(x1_adler, x2_adler, z: ZhouParams):
    """Converts dimensionless cell counts back to actual cell counts."""
    x1_real = x1_adler * z.k
    x2_real = x2_adler * (z.gamma * z.k21) / z.beta21
    return x1_real, x2_real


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

def randomize_magnitude(val: float, log_min: float, log_max: float) -> float:
    if val == 0.0:
        return 0.0
    mag = 10.0 ** np.random.uniform(log_min, log_max)
    return mag if val > 0 else -mag
def sample_plausible_SS_parameters(topology_params: AdlerParams) -> AdlerParams:
    """
    Samples parameters from biologically plausible ranges (Table 2)
    WHILE RESPECTING the structural 0s and signs of the topology.
    """

    return AdlerParams(
        omega=topology_params.omega,
        theta=topology_params.theta,
        # alpha: 1 to 100
        alpha12=randomize_magnitude(topology_params.alpha12, 0.0, 2.0),
        alpha21=randomize_magnitude(topology_params.alpha21, 0.0, 2.0),
        # beta: 0.1 to 10
        beta12=randomize_magnitude(topology_params.beta12, -1.0, 1.0),
        beta11=randomize_magnitude(topology_params.beta11, -1.0, 1.0),
        beta22=randomize_magnitude(topology_params.beta22, -1.0, 1.0),
        mu=1.0,
        # lam: 2 to 10 (always non-zero structurally)
        lam1=np.random.uniform(2.0, 10.0),
        lam2=np.random.uniform(2.0, 10.0),
    )


def sample_plausible_LL_parameters(topology_params: LLParams) -> LLParams:
    """
    Samples parameters from biologically plausible ranges for the L-L topology
    WHILE RESPECTING the structural 0s and signs.
    """

    return LLParams(
        omega=topology_params.omega,
        theta=topology_params.theta,

        # Secretion rates (beta): 0.1 to 10
        beta12=randomize_magnitude(topology_params.beta12, -1.0, 1.0),
        beta21=randomize_magnitude(topology_params.beta21, -1.0, 1.0),

        # Endocytosis by Stem cells (alpha_S): 1 to 100
        alpha12_S=randomize_magnitude(topology_params.alpha12_S, 0.0, 2.0),
        alpha21_S=randomize_magnitude(topology_params.alpha21_S, 0.0, 2.0),

        # Endocytosis by Differentiated cells (alpha_X): 1 to 100
        alpha12_X=randomize_magnitude(topology_params.alpha12_X, 0.0, 2.0),
        alpha21_X=randomize_magnitude(topology_params.alpha21_X, 0.0, 2.0),

        # Timescale ratio
        mu=1.0,

        # Differentiation/Growth rates (lam): 2 to 10
        lam1=np.random.uniform(2.0, 10.0),
        lam2=np.random.uniform(2.0, 10.0),
    )
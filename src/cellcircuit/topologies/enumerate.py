"""Combinatorial enumeration over interaction signs.

Two enumerators are provided:

- :func:`enumerate_topologies` walks the Adler 2-cell parameter space along
  the four "feedback" knobs (ω, θ) and three β/α sign axes. With the default
  axes this yields **144** topologies (4 × 4 × 3 × 3), matching the figure
  count in the Adler screening paper. Each topology is materialised as an
  :class:`AdlerParams` instance.

- :func:`enumerate_lsp_topologies` is the L-S-P-aware version: for each of
  the six pair types from :mod:`cellcircuit.lsp`, walk the same sign axes
  and emit a (pair_name, params) tuple. Useful for the systematic loop you
  described: "loop through these six combinations to identify which
  topologies lead to stable phase diagrams".

Each :class:`TopologySpec` records both the parameter values and a short
human-readable signature so screen results can be tabulated.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import IntEnum
from itertools import product
from typing import Iterator

from ..core.params import AdlerParams


class InteractionSign(IntEnum):
    NEG = -1
    NONE = 0
    POS = 1


@dataclass
class TopologySpec:
    name: str
    params: AdlerParams
    descriptor: dict   # human-readable {axis: value} mapping
    pair: str | None = None   # populated by enumerate_lsp_topologies


def _build_params(omega: float, theta: float,
                  alpha12_sign: int, alpha21_sign: int,
                  beta11_sign: int, beta12_sign: int,
                  base: AdlerParams) -> AdlerParams:
    """Apply sign flags to the base parameter set.

    ``+1`` keeps the magnitude, ``0`` zeros out the term, ``-1`` flips its
    sign. (Physically only +1 and 0 make sense for α and β — the −1 case is
    useful for exploring antagonistic / inhibitory variants but you should
    interpret the resulting trajectories with care.)
    """
    def _sign(value: float, flag: int) -> float:
        if flag == 0:
            return 0.0
        if flag < 0:
            return -abs(value)
        return abs(value)

    return AdlerParams(
        omega=omega,
        theta=theta,
        alpha21=_sign(base.alpha21, alpha21_sign),
        alpha12=_sign(base.alpha12, alpha12_sign),
        beta11=_sign(base.beta11, beta11_sign),
        beta12=_sign(base.beta12, beta12_sign),
        mu=base.mu,
        lam1=base.lam1,
        lam2=base.lam2,
    )


def enumerate_topologies(
    base: AdlerParams | None = None,
    *,
    omega_values: tuple[float, ...] = (-1.0, 0.0, 1.0),
    theta_values: tuple[float, ...] = (-1.0, 0.0, 1.0),
    alpha_signs: tuple[int, ...] = (0, 1),
    beta_signs: tuple[int, ...] = (0, 1),
) -> Iterator[TopologySpec]:
    """Yield all 2-cell topologies in the Cartesian product of the axes.

    Default product size: ``3 × 3 × 2 × 2 × 2 × 2 = 144`` — the published
    Adler screening grid. Override ``alpha_signs=(−1, 0, 1)`` etc. if you
    want to expand into inhibitory variants.
    """
    b = base if base is not None else AdlerParams()
    for omega, theta, a12, a21, b11, b12 in product(
        omega_values, theta_values, alpha_signs, alpha_signs,
        beta_signs, beta_signs,
    ):
        params = _build_params(omega, theta, a12, a21, b11, b12, b)
        descriptor = dict(omega=omega, theta=theta,
                          alpha12=a12, alpha21=a21,
                          beta11=b11, beta12=b12)
        name = (f"w{int(omega):+d}_t{int(theta):+d}_"
                f"a12{a12}_a21{a21}_b11{b11}_b12{b12}")
        yield TopologySpec(name=name, params=params, descriptor=descriptor)


def enumerate_lsp_topologies(
    base: AdlerParams | None = None,
    *,
    pair_names: tuple[str, ...] = ("LL", "LS", "LP", "SS", "SP", "PP"),
    omega_values: tuple[float, ...] = (-1.0, 0.0, 1.0),
    theta_values: tuple[float, ...] = (-1.0, 0.0, 1.0),
    alpha_signs: tuple[int, ...] = (0, 1),
    beta_signs: tuple[int, ...] = (0, 1),
) -> Iterator[TopologySpec]:
    """As :func:`enumerate_topologies`, additionally tagged by L-S-P pair name."""
    for pair in pair_names:
        for spec in enumerate_topologies(
            base,
            omega_values=omega_values, theta_values=theta_values,
            alpha_signs=alpha_signs, beta_signs=beta_signs,
        ):
            yield TopologySpec(
                name=f"{pair}::{spec.name}",
                params=spec.params,
                descriptor={**spec.descriptor, "pair": pair},
                pair=pair,
            )

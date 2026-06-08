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

from core import AdlerParams
from core.params import LLParams, BaseParams
import re

class InteractionSign(IntEnum):
    NEG = -1
    NONE = 0
    POS = 1


@dataclass
class TopologySpec:
    name: str
    params: BaseParams
    descriptor: dict   # human-readable {axis: value} mapping
    pair: str | None = None   # populated by enumerate_lsp_topologies


def _sign(value: float, flag: int) -> float:
    """Apply sign flags to the base parameter set.

    ``+1`` keeps the magnitude, ``0`` zeros out the term, ``-1`` flips its
    sign. (Physically only +1 and 0 make sense for α and β — the −1 case is
    useful for exploring antagonistic / inhibitory variants but you should
    interpret the resulting trajectories with care.)
    """
    if flag == 0:
        return 0.0
    if flag < 0:
        return -abs(value)
    return abs(value)

def SS_topology_name_to_spec(topology_name: str) -> TopologySpec:
    w, t, a12, a21, b11, b22=topology_name_to_params(topology_name)
    return SS_params_to_spec(omega=w, theta=t, a12=a12, a21=a21, b11=b11, b22=b22)
def signed_name(x):
    return "0" if x == 0 else f"{int(x):+d}"

def SS_params_to_spec(omega, theta, a12, a21, b11, b22, base=None):
    base = base if base is not None else AdlerParams()
    params = AdlerParams(
        omega=omega,
        theta=theta,
        alpha21=_sign(base.alpha21, a21),
        alpha12=_sign(base.alpha12, a12),
        beta11=_sign(base.beta11, b11),
        beta22=_sign(base.beta11, b22),
        mu=base.mu,
        lam1=base.lam1,
        lam2=base.lam2,
    )
    descriptor = dict(omega=omega, theta=theta,
                      alpha12=a12, alpha21=a21,
                      beta11=b11, beta22=b22)
    name = (
        f"w{signed_name(omega)}_"
        f"t{signed_name(theta)}_"
        f"a12{a12}_a21{a21}_b11{b11}_b22{b22}"
    )
    return TopologySpec(name=name, params=params, descriptor=descriptor)


def enumerate_SS_topologies(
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
    base = base if base is not None else AdlerParams()
    for omega, theta, a12, a21, b11, b22 in product(
        omega_values, theta_values, alpha_signs, alpha_signs,
        beta_signs, beta_signs,
    ):

        yield SS_params_to_spec(omega, theta, a12, a21, b11, b22, base=base)


def enumerate_LL_topologies(
    base: LLParams | None = None,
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
    base = base if base is not None else LLParams()
    for omega, theta, a12s, a21s, a12x, a21x in product(
        omega_values, theta_values, alpha_signs, alpha_signs,
        alpha_signs, alpha_signs,
    ):
        params = LLParams(
            omega=omega,
            theta=theta,
            alpha21_S=_sign(base.alpha21_S, a21s),
            alpha12_S=_sign(base.alpha12_S, a12s),
            alpha12_X=_sign(base.alpha12_X, a12x),
            alpha21_X=_sign(base.alpha21_X, a21x),
            mu=base.mu,
            lam1=base.lam1,
            lam2=base.lam2,
        )
        descriptor = dict(omega=omega, theta=theta,
                          alpha12_s=a12s, alpha21_s=a21s,
                          alpha12_x=a12x, alpha21_x=a21x)
        name = (f"w{int(omega):+d}_t{int(theta):+d}_"
                f"a12s{a12s}_a21s{a21s}_a12x{a12x}_a21x{a21x}")
        yield TopologySpec(name=name, params=params, descriptor=descriptor)

def topology_name_to_params(topology_name):
    # Extract the values using regex
    match = re.match(r"w([+-]?\d+)_t([+-]?\d+)_a12(\d)_a21(\d)_b11(\d)_b22(\d)", topology_name)
    if not match:
        raise ValueError(f"Invalid topology name: {topology_name}")

    w, t, a12, a21, b11, b22 = map(int, match.groups())
    return w, t, a12, a21, b11, b22

def get_topology_grid_coordinates(topology_name: str) -> tuple[int, int]:
    """Returns the (row, col) 0-indexed coordinate for Adler Fig S2."""
    w, t, a12, a21, b11, b22 = topology_name_to_params(topology_name)
    # Calculate Row (i) and Col (j) using the paper's axis logic
    row = (w + 1) * 4 + (a21 * 2) + b11
    col = (t + 1) * 4 + (a12 * 2) + b22
    return row, col
def sort_results(results):
    return sorted(
        results,
        key=lambda r: (
            get_topology_grid_coordinates(r["spec"]["name"])[0],
            get_topology_grid_coordinates(r["spec"]["name"])[1],
        )
    )
# def enumerate_lsp_topologies(
#     base: AdlerParams | None = None,
#     *,
#     pair_names: tuple[str, ...] = ("LL", "LS", "LP", "SS", "SP", "PP"),
#     omega_values: tuple[float, ...] = (-1.0, 0.0, 1.0),
#     theta_values: tuple[float, ...] = (-1.0, 0.0, 1.0),
#     alpha_signs: tuple[int, ...] = (0, 1),
#     beta_signs: tuple[int, ...] = (0, 1),
# ) -> Iterator[TopologySpec]:
#     """As :func:`enumerate_topologies`, additionally tagged by L-S-P pair name."""
#     for pair in pair_names:
#         for spec in enumerate_SS_topologies(
#             base,
#             omega_values=omega_values, theta_values=theta_values,
#             alpha_signs=alpha_signs, beta_signs=beta_signs,
#         ):
#             yield TopologySpec(
#                 name=f"{pair}::{spec.name}",
#                 params=spec.params,
#                 descriptor={**spec.descriptor, "pair": pair},
#                 pair=pair,
#             )

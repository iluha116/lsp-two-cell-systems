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

from core import AdlerParams
from core.params import LLParams, BaseParams

import re
from abc import ABC, abstractmethod
from dataclasses import dataclass
from enum import IntEnum
from itertools import product
from typing import Iterator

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

def _signed_name(x: float) -> str:
    return "0" if x == 0 else f"{int(x):+d}"


# ---------------------------------------------------------------------------
# 1. ABSTRACT BASE ENUMERATOR
# ---------------------------------------------------------------------------
class TopologyEnumerator(ABC):
    """Base class for walking parameter spaces and parsing topology names."""

    @abstractmethod
    def enumerate_topologies(self, base=None, **kwargs) -> Iterator[TopologySpec]:
        """Yields all topologies in the defined Cartesian product."""
        pass

    @abstractmethod
    def name_to_params_dict(self, topology_name: str) -> dict[str, int]:
        """Parses a topology name string into a dictionary of integer flags."""
        pass

    @abstractmethod
    def params_to_spec(self, base=None, **flags) -> TopologySpec:
        """Converts integer flags into a concrete TopologySpec."""
        pass

    @abstractmethod
    def get_grid_coordinates(self, topology_name: str) -> tuple[int, int]:
        """Maps a topology name to a (row, col) for plotting/sorting."""
        pass

    def name_to_spec(self, topology_name: str, base=None) -> TopologySpec:
        """Generic method that parses a name and builds the spec."""
        flags = self.name_to_params_dict(topology_name)
        return self.params_to_spec(base=base, **flags)

    def sort_results(self, results: list[dict]) -> list[dict]:
        """Sorts screen results logically based on their grid coordinates."""
        return sorted(
            results,
            key=lambda r: self.get_grid_coordinates(r["spec"]["name"])
        )

    def filter_results(self, results: list[dict], filters: dict) -> list[dict]:
        """Filter results based on descriptor criteria.

        Args:
            results: List of result dictionaries with 'spec' containing 'descriptor'
            filters: Dictionary with keys from descriptor and comparison values.
                     Values can be:
                     - Plain numbers for equality: {'a12': 0}
                     - String with operator: {'b22': '>0', 'theta': '=-1'}

        Returns:
            Filtered list of results matching ALL criteria (AND logic)

        """

        def matches_criteria(descriptor: dict, filters: dict) -> bool:
            """Check if descriptor matches all filter criteria."""
            for key, criterion in filters.items():
                if key not in descriptor:
                    return False

                value = descriptor[key]

                # Parse criterion
                if isinstance(criterion, str):
                    # String format: '>0', '=0', '<1', etc.
                    if criterion[0] in '><=' and criterion[1:].lstrip('-').isdigit():
                        operator = criterion[0]
                        if operator == '>' and criterion[1] == '=':
                            # Handle '>=' case
                            operator = '>='
                            threshold = float(criterion[2:])
                        elif operator == '<' and criterion[1] == '=':
                            # Handle '<=' case
                            operator = '<='
                            threshold = float(criterion[2:])
                        elif operator == '=':
                            threshold = float(criterion[1:])
                            operator = '=='
                        else:
                            threshold = float(criterion[1:])

                        # Apply comparison
                        if operator == '>':
                            if not (value > threshold):
                                return False
                        elif operator == '>=':
                            if not (value >= threshold):
                                return False
                        elif operator == '<':
                            if not (value < threshold):
                                return False
                        elif operator == '<=':
                            if not (value <= threshold):
                                return False
                        elif operator == '==':
                            if not (value == threshold):
                                return False
                    else:
                        # If not a valid operator format, treat as equality
                        if value != float(criterion):
                            return False
                else:
                    # Numeric format: assume equality
                    if value != criterion:
                        return False

            return True

        return [result for result in results if matches_criteria(self.name_to_params_dict(result["spec"]["name"]), filters)]


# ---------------------------------------------------------------------------
# 2. SS ENUMERATOR (Fibroblast-Macrophage)
# ---------------------------------------------------------------------------
class SSEnumerator(TopologyEnumerator):

    def enumerate_topologies(
            self,
            base: AdlerParams | None = None,
            *,
            omega_values: tuple[float, ...] = (-1.0, 0.0, 1.0),
            theta_values: tuple[float, ...] = (-1.0, 0.0, 1.0),
            alpha_signs: tuple[int, ...] = (0, 1),
            beta_signs: tuple[int, ...] = (0, 1),
    ) -> Iterator[TopologySpec]:
        for omega, theta, a12, a21, b11, b22 in product(
                omega_values, theta_values, alpha_signs, alpha_signs,
                beta_signs, beta_signs,
        ):
            yield self.params_to_spec(
                base=base, omega=omega, theta=theta,
                a12=a12, a21=a21, b11=b11, b22=b22
            )

    def name_to_params_dict(self, topology_name: str) -> dict[str, int]:
        match = re.match(r"w([+-]?\d+)_t([+-]?\d+)_a12(\d)_a21(\d)_b11(\d)_b22(\d)", topology_name)
        if not match:
            raise ValueError(f"Invalid SS topology name: {topology_name}")
        w, t, a12, a21, b11, b22 = map(int, match.groups())
        return dict(omega=w, theta=t, a12=a12, a21=a21, b11=b11, b22=b22)

    def params_to_spec(self, base: AdlerParams | None = None, **flags) -> TopologySpec:
        base = base if base is not None else AdlerParams()
        omega, theta = flags["omega"], flags["theta"]
        a12, a21 = flags["a12"], flags["a21"]
        b11, b22 = flags["b11"], flags["b22"]

        params = AdlerParams(
            omega=omega, theta=theta,
            alpha21=_sign(base.alpha21, a21),
            alpha12=_sign(base.alpha12, a12),
            beta11=_sign(base.beta11, b11),
            beta22=_sign(base.beta11, b22),  # Assuming base.beta11 scales both
            mu=base.mu, lam1=base.lam1, lam2=base.lam2,
        )
        name = f"w{_signed_name(omega)}_t{_signed_name(theta)}_a12{a12}_a21{a21}_b11{b11}_b22{b22}"
        return TopologySpec(name=name, params=params, descriptor=flags)

    def get_grid_coordinates(self, topology_name: str) -> tuple[int, int]:
        import pandas as pd
        from cellcircuit.topologies.theoretical_topologies_categorization import TOPOLOGY_CSV, normalize_topology_name

        # Load the CSV once (ideally cache this)
        df = pd.read_csv(TOPOLOGY_CSV)
        df["topology_id"] = df["topology_id"].apply(normalize_topology_name)

        # Find this topology
        row_data = df[df["topology_id"] == topology_name]
        if row_data.empty:
            raise ValueError(f"Topology {topology_name} not found in CSV")

        figure_order = row_data.iloc[0]["figure_order"]

        row = figure_order // 12
        col = figure_order % 12

        return row, col
        #flags = self.name_to_params_dict(topology_name)
        #i = flags["b11"] + 2*flags["a12"] + 4*flags["a21"]+ 8 * flags["a21"] + 16*(flags["omega"] + 1) + 48*(flags["theta"] + 2)
        #row = i // 12
        #col = i % 12
        # row = (flags["omega"] + 1) * 4 + (flags["a21"] * 2) + flags["b11"]
        # col = (flags["theta"] + 1) * 4 + (flags["a12"] * 2) + flags["b22"]
        #return row, col


# ---------------------------------------------------------------------------
# 3. LL ENUMERATOR (Stem Cell Progenitors)
# ---------------------------------------------------------------------------
class LLEnumerator(TopologyEnumerator):

    def enumerate_topologies(
            self,
            base: LLParams | None = None,
            *,
            omega_values: tuple[float, ...] = (-1.0, 0.0, 1.0),
            theta_values: tuple[float, ...] = (-1.0, 0.0, 1.0),
            alpha_signs: tuple[int, ...] = (0, 1),
    ) -> Iterator[TopologySpec]:
        for omega, theta, a12s, a21s, a12x, a21x in product(
                omega_values, theta_values, alpha_signs, alpha_signs,
                alpha_signs, alpha_signs,
        ):
            yield self.params_to_spec(
                base=base, omega=omega, theta=theta,
                a12s=a12s, a21s=a21s, a12x=a12x, a21x=a21x
            )

    def name_to_params_dict(self, topology_name: str) -> dict[str, int]:
        match = re.match(r"w([+-]?\d+)_t([+-]?\d+)_a12s(\d)_a21s(\d)_a12x(\d)_a21x(\d)", topology_name)
        if not match:
            raise ValueError(f"Invalid LL topology name: {topology_name}")
        w, t, a12s, a21s, a12x, a21x = map(int, match.groups())
        return dict(omega=w, theta=t, a12s=a12s, a21s=a21s, a12x=a12x, a21x=a21x)

    def params_to_spec(self, base: LLParams | None = None, **flags) -> TopologySpec:
        base = base if base is not None else LLParams()
        omega, theta = flags["omega"], flags["theta"]
        a12s, a21s = flags["a12s"], flags["a21s"]
        a12x, a21x = flags["a12x"], flags["a21x"]

        params = LLParams(
            omega=omega, theta=theta,
            alpha12_S=_sign(base.alpha12_S, a12s),
            alpha21_S=_sign(base.alpha21_S, a21s),
            alpha12_X=_sign(base.alpha12_X, a12x),
            alpha21_X=_sign(base.alpha21_X, a21x),
            mu=base.mu, lam1=base.lam1, lam2=base.lam2,
        )
        name = f"w{_signed_name(omega)}_t{_signed_name(theta)}_a12s{a12s}_a21s{a21s}_a12x{a12x}_a21x{a21x}"
        return TopologySpec(name=name, params=params, descriptor=flags)

    def get_grid_coordinates(self, topology_name: str) -> tuple[int, int]:
        """Calculates coordinates to perfectly map the L-L parameters onto a 12x12 grid."""
        flags = self.name_to_params_dict(topology_name)
        # We replace the b11/b22 axes with the a21x/a12x axes to maintain a 12x12 sorting structure
        row = (flags["omega"] + 1) * 4 + (flags["a21s"] * 2) + flags["a21x"]
        col = (flags["theta"] + 1) * 4 + (flags["a12s"] * 2) + flags["a12x"]
        return row, col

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

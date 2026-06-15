"""Catalog of the six pairwise 2-cell circuits over {Labile, Stable, Permanent}.

The six **unordered** pairs are LL, LS, LP, SS, SP, PP. Because the Adler
2-cell skeleton is asymmetric (x1 has autocrine β11 on c21, x2 does not), the
ordering matters even for mixed pairs — we pick a canonical ordering where
the "more proliferative" archetype is cell-1 (so SS, SL, SP put Stable/Labile
first, and LP puts Labile first). This is a convention, not a constraint:
flip the cell arguments to PairCircuit if you want the mirror.

Convention used here:
    L → x1 over S, P
    S → x1 over P
    Within a homotypic pair both copies are identical.

This module is *only* a registry; it doesn't touch parameters. Pass an
:class:`AdlerParams` instance into ``PairCircuit`` to instantiate.
"""

from __future__ import annotations

from typing import Iterable, Iterator, Callable, Any, TypeAlias, Type, Optional

import numpy as np

from core.params import BaseParams
from topologies import  TopologySpec, SSEnumerator, LLEnumerator, TopologyEnumerator
from viz.topologies_visualization import draw_LL_circuit_network, draw_SS_circuit_network
from cellcircuit.core.params import AdlerParams, sample_plausible_SS_parameters, sample_plausible_LL_parameters

from .cells import CellType, Labile, Stable, Permanent
from .pair import PairCircuit, SSCircuit, LLCircuit

# Option A: Using TypeAlias (Recommended for Python 3.10+)
CircuitFactoryProduct: TypeAlias = tuple[
    tuple[Type[PairCircuit], CellType,CellType],
    TopologyEnumerator,
    Callable[[BaseParams], BaseParams],
    Callable[[Any],Any]
]

def _make_factory(cls1, cls2, clcell_circuit, enumerator, parameters_sampler, draw_circuit_network_fn):
    """Return a zero-arg factory producing fresh instances of (cls1, cls2)."""

    def factory(cc1=1.0, cc2=1.0) -> CircuitFactoryProduct:
        c1 = cls1()
        c2 = cls2()
        c1.carrying = cc1
        c2.carrying = cc2

        return (clcell_circuit,c1,c2), enumerator, parameters_sampler, draw_circuit_network_fn

    return factory


# Canonical ordering: cell1 is the "more proliferative" of the pair.
CATALOG: dict[str, Callable[[Optional[float],Optional[float]],CircuitFactoryProduct]] = {
    "LL": _make_factory(Labile, Labile, LLCircuit, LLEnumerator(), sample_plausible_LL_parameters, draw_LL_circuit_network),
    "LS": _make_factory(Labile, Stable, PairCircuit, LLEnumerator(), sample_plausible_SS_parameters, draw_LL_circuit_network),
    "LP": _make_factory(Labile, Permanent, PairCircuit, LLEnumerator(), sample_plausible_SS_parameters, draw_LL_circuit_network),
    "SS": _make_factory(Stable, Stable, SSCircuit, SSEnumerator(), sample_plausible_SS_parameters, draw_SS_circuit_network),
    "SP": _make_factory(Stable, Permanent, PairCircuit, LLEnumerator(), sample_plausible_SS_parameters, draw_LL_circuit_network),
    "PP": _make_factory(Permanent, Permanent, PairCircuit, LLEnumerator(), sample_plausible_SS_parameters, draw_LL_circuit_network),
}


def build_all_pairs(params: AdlerParams | None = None) -> Iterator[tuple[str, PairCircuit]]:
    """Yield ``(name, PairCircuit)`` for all six pairs.

    Useful for the systematic loop you described: feed each circuit into your
    analysis pipeline and tabulate which pairs admit stable phase portraits.
    """
    p = params if params is not None else AdlerParams()
    for name, factory in CATALOG.items():
        cell1, cell2 = factory()
        yield name, PairCircuit(cell1=cell1, cell2=cell2, params=p)

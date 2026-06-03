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

from typing import Iterable, Iterator

import numpy as np

from topologies import enumerate_LL_topologies, enumerate_SS_topologies
from ..core.params import AdlerParams
from .cells import CellType, Labile, Stable, Permanent
from .pair import PairCircuit


def _make_factory(cls1, cls2, enumerate_func):
    """Return a zero-arg factory producing fresh instances of (cls1, cls2)."""

    def factory() -> tuple[CellType, CellType, callable]:
        c1 = cls1()
        c2 = cls2()
        if isinstance(c2, Stable):
            c2.carrying = np.inf

        return c1, c2, enumerate_func

    return factory


# Canonical ordering: cell1 is the "more proliferative" of the pair.
CATALOG: dict[str, callable] = {
    "LL": _make_factory(Labile, Labile, enumerate_LL_topologies),
    "LS": _make_factory(Labile, Stable, enumerate_LL_topologies),
    "LP": _make_factory(Labile, Permanent, enumerate_LL_topologies),
    "SS": _make_factory(Stable, Stable, enumerate_SS_topologies),
    "SP": _make_factory(Stable, Permanent, enumerate_LL_topologies),
    "PP": _make_factory(Permanent, Permanent, enumerate_LL_topologies),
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

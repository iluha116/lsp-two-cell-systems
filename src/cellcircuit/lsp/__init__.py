"""L-S-P pairwise expansion framework.

Builds six separate **two-cell** models by combining the three cell archetypes
{Labile, Stable, Permanent} pairwise: LL, LS, LP, SS, SP, PP.

The 2-cell ODE skeleton from Adler is kept intact (QSS-resolved complexes
``c12, c21`` from the same algebraic system) — only the per-cell *kinetic
law* is swapped via the :class:`CellType` strategy interface.

Typical use::

    from cellcircuit.lsp import CATALOG, PairCircuit
    from cellcircuit.core import AdlerParams

    for name, (kind1, kind2) in CATALOG.items():
        circuit = PairCircuit(kind1, kind2, params=AdlerParams())
        rhs = circuit.rhs
        # ... feed rhs into solve_ivp, find_fixed_points, streamplot, etc.
"""

from .cells import (
    CellType,
    Labile,
    Stable,
    Permanent,
)
from .pair import PairCircuit
from .catalog import CATALOG, build_all_pairs

__all__ = [
    "CellType",
    "Labile",
    "Stable",
    "Permanent",
    "PairCircuit",
    "CATALOG",
    "build_all_pairs",
]

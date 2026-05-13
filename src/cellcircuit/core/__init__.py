"""Core ODE engine: parameter dataclasses, QSS solver, and the canonical
Adler / Zhou / multi-cell right-hand sides.

Nothing in this subpackage imports from :mod:`cellcircuit.viz` or
:mod:`cellcircuit.lsp` — the math core is self-contained and dashboard-safe.
"""

from .params import AdlerParams, ZhouParams, NCellParams
from .qss import solve_qss, solve_qss_grid
from .adler import (
    adler_field,
    adler_field_nocc,
    adler_field_cc,
    adler_full_dae_rhs,
)
from .zhou import zhou_field, zhou_field_model2
from .ncell import three_cell_chain_rhs, four_cell_rhs
from .integrate import integrate_rhs, integrate_field_qss

__all__ = [
    "AdlerParams",
    "ZhouParams",
    "NCellParams",
    "solve_qss",
    "solve_qss_grid",
    "adler_field",
    "adler_field_nocc",
    "adler_field_cc",
    "adler_full_dae_rhs",
    "zhou_field",
    "zhou_field_model2",
    "three_cell_chain_rhs",
    "four_cell_rhs",
    "integrate_rhs",
    "integrate_field_qss",
]

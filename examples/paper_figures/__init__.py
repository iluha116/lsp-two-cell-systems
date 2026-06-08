"""Core ODE engine: parameter dataclasses, QSS solver, and the canonical
Adler / Zhou / multi-cell right-hand sides.

Nothing in this subpackage imports from :mod:`cellcircuit.viz` or
:mod:`cellcircuit.lsp` — the math core is self-contained and dashboard-safe.
"""

from .adler_fig1e_phase import plot_phase_diagram

__all__ = [
    "plot_phase_diagram",
]

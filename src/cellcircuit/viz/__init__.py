"""Visualization layer — matplotlib only, fully decoupled from the math core.

Nothing in this subpackage is imported by :mod:`cellcircuit.core`,
:mod:`cellcircuit.analysis`, :mod:`cellcircuit.lsp`, or
:mod:`cellcircuit.topologies`. That decoupling is the whole point: when you
later wrap any of those engines in Streamlit, you can re-use them without
dragging matplotlib into the runtime.
"""

from .phase import phase_portrait, overlay_trajectory, mark_fixed_points, plot_phase_diagram
from .facets import faceted_grid
from .topologies_visualization import plot_simulated_topology_grid
__all__ = [
    "phase_portrait",
    "overlay_trajectory",
    "mark_fixed_points",
    "plot_phase_diagram",
    "faceted_grid",
    "plot_simulated_topology_grid"
]

"""Reproduce Adler Fig 1E: phase portrait with three trajectories.

Now implemented using the generalized L-S-P PairCircuit (S-S topology).
Parameters: ω=-1, θ=0, α21=10, α12=1, β12=3.4, β11=6.8, μ=1, λ1=3.7, λ2=2.2.
"""

from __future__ import annotations

from cellcircuit.core import AdlerParams, integrate_field_qss
from cellcircuit.lsp import PairCircuit, Stable
from cellcircuit.viz import phase_portrait, overlay_trajectory
from lsp.pair import SSCircuit
from viz import plot_phase_diagram
from ._figures_common import save
import numpy as np


def main():
    params = AdlerParams()  # canonical interaction defaults

    # 1. Build the S-S circuit using the generalized cell strategies.
    # We must explicitly map lam1 and lam2 since the second cell grows slower.
    cell1 = Stable(lam=params.lam1)
    cell2 = Stable(lam=params.lam2, carrying=np.inf)
    circuit = SSCircuit(cell1, cell2, params)
    ax = plot_phase_diagram(circuit, title="Adler Fig 1E (S-S Topology) — phase portrait")
    path = save(ax.figure, "adler_fig1e_phase_ss")
    print(f"Saved: {path}")

if __name__ == "__main__":
    main()
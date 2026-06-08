"""Reproduce Adler Fig 1E: phase portrait with three trajectories.

Now implemented using the generalized L-S-P PairCircuit (S-S topology).
Parameters: ω=-1, θ=0, α21=10, α12=1, β12=3.4, β11=6.8, μ=1, λ1=3.7, λ2=2.2.
"""

from __future__ import annotations

from cellcircuit.core import AdlerParams, integrate_field_qss
from cellcircuit.lsp import PairCircuit, Stable
from cellcircuit.viz import phase_portrait, overlay_trajectory
from ._figures_common import save
import numpy as np
def plot_phase_diagram(
    params,
    cell1,
    cell2,
):
    circuit = PairCircuit(cell1, cell2, params)

    # 2. Wrap the class RHS method for the streamplot
    def field_fn(x1, x2):
        return circuit.rhs(0.0, (x1, x2))

    ax = phase_portrait(
        field_fn,
        x1_range=(-0.02, 1.0),
        x2_range=(-0.05, 3.0),
        n=35,
        title="Adler Fig 1E (S-S Topology) — phase portrait",
    )

    initial_conditions = [
        ((0.3, 0.5), "tab:blue"),
        ((0.05, 0.5), "tab:red"),
        ((0.2, 0), "darkgreen"),
    ]

    for ic, color in initial_conditions:
        # Wrap circuit.rhs so the integrator can swallow the kwargs safely
        t, x1, x2 = integrate_field_qss(
            lambda t_, y_, _params=None: circuit.rhs(t_, y_),
            ic,
            t_span=(0, 30),
            n_points=400
        )
        overlay_trajectory(ax, t, x1, x2, color=color)
    return ax

def main():
    params = AdlerParams()  # canonical interaction defaults

    # 1. Build the S-S circuit using the generalized cell strategies.
    # We must explicitly map lam1 and lam2 since the second cell grows slower.
    cell1 = Stable(lam=params.lam1)
    cell2 = Stable(lam=params.lam2, carrying=np.inf)
    ax = plot_phase_diagram(params, cell1, cell2)
    path = save(ax.figure, "adler_fig1e_phase_ss")
    print(f"Saved: {path}")

if __name__ == "__main__":
    main()
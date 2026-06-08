"""Reproduce Adler Fig S1: timecourse including c12(t), c21(t).

Now implemented using the generalized PairCircuit. Instead of a stiff 4-state
DAE relaxation, we integrate the 2-state QSS system and algebraically reconstruct
the c12 and c21 trajectories post-integration.

Initial conditions (x1, x2) = (0.1, 0.2), integrated to t=100.
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt

from cellcircuit.core import AdlerParams, integrate_rhs
from cellcircuit.lsp import PairCircuit, Stable
from _figures_common import save


def main():
    params = AdlerParams()

    # Build the standard S-S circuit
    cell1 = Stable(lam=params.lam1, carrying=1.0)
    cell2 = Stable(lam=params.lam2, carrying=np.inf)  # <--- Turn off contact inhibition for x2
    circuit = PairCircuit(cell1, cell2, params)

    # 1. Integrate the 2-state system (only x1 and x2)
    sol = integrate_rhs(
        lambda t, y: circuit.rhs(t, y),
        y0=(0.1, 0.2),  # Only need initial states for x1 and x2 now
        t_span=(0.0, 100.0),
        method="LSODA",
        rtol=1e-9, atol=1e-12,
    )

    x1_traj = sol.y[0]
    x2_traj = sol.y[1]

    # 2. Reconstruct the c12(t) and c21(t) growth factor trajectories
    c12_traj = np.zeros_like(sol.t)
    c21_traj = np.zeros_like(sol.t)

    for i, (x1, x2) in enumerate(zip(x1_traj, x2_traj)):
        # Calculate what the growth factors must have been at this exact time step
        c12, c21 = circuit._resolve_qss(x1, x2)
        c12_traj[i] = c12
        c21_traj[i] = c21

    # 3. Plot all four curves
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.plot(sol.t, x1_traj, label="x1(t)", lw=2)
    ax.plot(sol.t, x2_traj, label="x2(t)", lw=2)
    ax.plot(sol.t, c12_traj, "--", label="c12(t)", alpha=0.7)
    ax.plot(sol.t, c21_traj, "--", label="c21(t)", alpha=0.7)

    ax.set_xlabel("t")
    ax.set_ylabel("value")
    ax.set_title("Adler Fig S1 — QSS reconstructed timecourse")
    ax.legend()
    fig.tight_layout()

    path = save(fig, "adler_figS1_reconstructed")
    print(f"Saved: {path}")


if __name__ == "__main__":
    main()
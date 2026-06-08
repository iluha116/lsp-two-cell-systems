"""Reproduce Zhou Fig 5D-E: dimensional model integration with default params.

State ``(c12, c21, x1, x2)``. The notebook computes the steady state
algebraically; here we integrate to t=T_END and read off the asymptotic value.
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt

from cellcircuit.core import ZhouParams, zhou_field, integrate_rhs
from _figures_common import save


def main():
    params = ZhouParams()  # Fig 5D defaults

    # Initial conditions from the notebook
    y0 = (813.0, 266.0, 100.0, 100.0)  # (c12_0, c21_0, x1_0, x2_0)
    sol = integrate_rhs(zhou_field, y0, t_span=(0, 200), params=params,
                        method="LSODA", t_eval=np.linspace(0, 200, 500),
                        rtol=1e-8, atol=1e-3)

    fig, axes = plt.subplots(2, 1, figsize=(7, 5), sharex=True)
    axes[0].plot(sol.t, sol.y[2], label="x1 (fibroblast)", color="tab:green")
    axes[0].plot(sol.t, sol.y[3], label="x2 (macrophage)", color="tab:purple")
    axes[0].set_ylabel("cell count")
    axes[0].set_title("Zhou Fig 5D — dimensional populations")
    axes[0].legend()

    axes[1].plot(sol.t, sol.y[0], "--", label="c12 (PDGF·R)", color="tab:gray")
    axes[1].plot(sol.t, sol.y[1], "--", label="c21 (CSF1·R)", color="tab:olive")
    axes[1].set_xlabel("t"); axes[1].set_ylabel("complex")
    axes[1].legend()

    print(f"Asymptotic populations: x1≈{sol.y[2, -1]:.1f}, x2≈{sol.y[3, -1]:.1f}")

    fig.tight_layout()
    path = save(fig, "zhou_fig5d_dimensional")
    print(f"Saved: {path}")


if __name__ == "__main__":
    main()

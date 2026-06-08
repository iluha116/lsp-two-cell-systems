"""Reproduce Adler Fig 4C: 3-cell chain (sol31) time-courses.

State ``(x1, x2, x3)``. x2's growth uses the logical-AND product
``c12·c32/[(1+c12)(1+c32)]``. Two initial conditions are shown to demonstrate
basin-of-attraction structure.
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt

from cellcircuit.core import NCellParams, three_cell_chain_rhs, integrate_rhs
from _figures_common import save


def main():
    params = NCellParams.adler_chain()

    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))
    for ax, y0, title in zip(
        axes,
        [(0.01 / 1.1, 0.04 / 2.5, 0.0085 / 0.8),
         (0.5 / 1.1, 0.5 / 2.5, 0.5 / 0.8)],
        ["small IC", "balanced IC"],
    ):
        sol = integrate_rhs(three_cell_chain_rhs, y0, t_span=(0, 6),
                            params=params, method="LSODA",
                            t_eval=np.linspace(0, 6, 300),
                            rtol=1e-8, atol=1e-10)
        for k, lbl in enumerate(["x1", "x2", "x3"]):
            ax.plot(sol.t, sol.y[k], label=lbl, lw=1.8)
        ax.set_yscale("symlog", linthresh=1e-3)
        ax.set_xlabel("t"); ax.set_ylabel("density")
        ax.set_title(title); ax.legend()

    fig.suptitle("Adler Fig 4C — 3-cell chain (sol31)")
    fig.tight_layout()
    path = save(fig, "adler_fig4c_3cell")
    print(f"Saved: {path}")


if __name__ == "__main__":
    main()

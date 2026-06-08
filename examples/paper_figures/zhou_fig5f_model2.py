"""Reproduce Zhou Fig 5F: ``model2`` with mutual cross-inhibition.

Adds the (1 − c21/(k21+c21)) factor on β12 production of c12. Plotted as an
arrow grid in log-log (x1, x2) space — each grid point is integrated for a
short time and we draw an arrow from start to end.
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt

from cellcircuit.core import ZhouParams, zhou_field_model2, integrate_rhs
from _figures_common import save


def main():
    # Fig 5F params (notebook):
    params = ZhouParams(
        k12=6.982e6, k21=4.18e6,
        alpha12=9.33e6, alpha21=241_000.0,
        beta11=6.03e6, beta12=8.12e6, beta21=5.64e6,
        gammax=100.0, k=1.0e6,
        lam1=1.15, lam2=1.2, mu1=0.7, mu2=0.76,
    )

    # Initial-condition grid in log space.
    log_x = np.arange(0.0, 6.01, 0.5)
    fig, ax = plt.subplots(figsize=(5.5, 5.5))

    for lx1 in log_x:
        for lx2 in log_x:
            y0 = (813.0, 266.0, 10.0 ** lx1, 10.0 ** lx2)
            try:
                sol = integrate_rhs(zhou_field_model2, y0, t_span=(0, 5),
                                    params=params, method="LSODA",
                                    rtol=1e-6, atol=1e-2)
            except Exception:
                continue
            x1_end = sol.y[2, -1]
            x2_end = sol.y[3, -1]
            if x1_end >= 10.0 and x2_end >= 10.0:
                ax.annotate("", xy=(np.log10(x1_end), np.log10(x2_end)),
                            xytext=(lx1, lx2),
                            arrowprops=dict(arrowstyle="->", lw=0.5, color="0.3"))

    ax.set_xlim(-0.2, 6.2); ax.set_ylim(-0.2, 6.2)
    ax.set_xlabel("log10 x1 (fibroblast)")
    ax.set_ylabel("log10 x2 (macrophage)")
    ax.set_title("Zhou Fig 5F — model2 flow field")
    ax.set_aspect("equal")
    fig.tight_layout()
    path = save(fig, "zhou_fig5f_model2")
    print(f"Saved: {path}")


if __name__ == "__main__":
    main()

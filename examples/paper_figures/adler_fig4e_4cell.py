"""Reproduce Adler Fig 4E: 4-cell topology (sol4) time-courses.

x4 is a permanent reservoir supplying a survival factor via complex c4 to
x1, x2, and x3. Three initial conditions illustrate the resilience added by
the reservoir.
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt

from cellcircuit.core import NCellParams, four_cell_rhs, integrate_rhs
from _figures_common import save


def main():
    params = NCellParams.adler_four()

    fig, ax = plt.subplots(figsize=(6, 4))

    for y0, color, label in [
        ((0.5, 0.5, 0.5, 0.5), "tab:blue", "balanced"),
        ((0.03, 0.03, 0.03, 0.5), "tab:orange", "small x1-3, full x4"),
        ((0.5, 0.5, 0.5, 0.03), "tab:red", "balanced, depleted x4"),
    ]:
        sol = integrate_rhs(four_cell_rhs, y0, t_span=(0, 6),
                            params=params, method="LSODA",
                            t_eval=np.linspace(0, 6, 300),
                            rtol=1e-8, atol=1e-10)
        for k in range(4):
            ax.plot(sol.t, sol.y[k], color=color,
                    alpha=0.8 - 0.1 * k,
                    label=f"{label}: x{k+1}" if k == 0 else None)

    ax.set_xlabel("t"); ax.set_ylabel("density")
    ax.set_title("Adler Fig 4E — 4-cell with survival reservoir (sol4)")
    ax.legend()
    fig.tight_layout()
    path = save(fig, "adler_fig4e_4cell")
    print(f"Saved: {path}")


if __name__ == "__main__":
    main()

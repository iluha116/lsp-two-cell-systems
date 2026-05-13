"""Reproduce Adler Fig S1: full DAE timecourse including c12(t), c21(t).

Uses the 4-state relaxation DAE from :func:`adler_full_dae_rhs`. Initial
conditions ``(c12, c21, x1, x2) = (1, 1, 0.1, 0.2)``, integrated to t=100.
"""

from __future__ import annotations

import matplotlib.pyplot as plt

from cellcircuit.core import AdlerParams, adler_full_dae_rhs, integrate_rhs
from _common import save


def main():
    params = AdlerParams()

    sol = integrate_rhs(
        adler_full_dae_rhs,
        y0=(1.0, 1.0, 0.1, 0.2),
        t_span=(0.0, 100.0),
        params=params,
        method="LSODA",
        rtol=1e-9, atol=1e-12,
    )

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.plot(sol.t, sol.y[2], label="x1(t)", lw=2)
    ax.plot(sol.t, sol.y[3], label="x2(t)", lw=2)
    ax.plot(sol.t, sol.y[0], "--", label="c12(t)", alpha=0.7)
    ax.plot(sol.t, sol.y[1], "--", label="c21(t)", alpha=0.7)
    ax.set_xlabel("t"); ax.set_ylabel("value")
    ax.set_title("Adler Fig S1 — full DAE timecourse")
    ax.legend()
    fig.tight_layout()

    path = save(fig, "adler_figS1_dae")
    print(f"Saved: {path}")


if __name__ == "__main__":
    main()

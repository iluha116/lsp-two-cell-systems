"""Reproduce Adler Fig 1F: time-course curves for nine initial conditions
across three basins (red, green, blue), each fed into the canonical
two-cell circuit.
"""

from __future__ import annotations

import matplotlib.pyplot as plt

from cellcircuit.core import AdlerParams, adler_field, integrate_field_qss
from _common import save


GROUPS = {
    "tab:red": [(0.01, 0.5), (0.05, 0.5), (0.005, 0.5)],
    "darkgreen": [(0.2, 0), (0.4, 0), (0.6, 0)],
    "tab:blue": [(0.3, 0.5), (0.4, 0.5), (0.5, 0.5)],
}


def main():
    params = AdlerParams()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 3.6))

    for color, ics in GROUPS.items():
        for ic in ics:
            t, x1, x2 = integrate_field_qss(adler_field, ic, t_span=(0, 25),
                                            params=params, n_points=400)
            ax1.plot(t, x1, color=color, alpha=0.85)
            ax2.plot(t, x2, color=color, alpha=0.85)

    ax1.set_title("x1(t)")
    ax1.set_xlabel("t"); ax1.set_ylabel("x1")
    ax2.set_title("x2(t)")
    ax2.set_xlabel("t"); ax2.set_ylabel("x2")
    fig.suptitle("Adler Fig 1F — time-courses")
    fig.tight_layout()

    path = save(fig, "adler_fig1f_timecourses")
    print(f"Saved: {path}")


if __name__ == "__main__":
    main()

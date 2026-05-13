"""Reproduce Adler Fig 1E: phase portrait with three trajectories.

Parameters (from the notebook): ω=-1, θ=0, α21=10, α12=1, β12=3.4, β11=6.8,
μ=1, λ1=3.7, λ2=2.2. Three trajectories: (0.3, 0.5) blue, (0.05, 0.5) red,
(0.2, 0) dark-green. Integrated over t∈[0, 30].
"""

from __future__ import annotations

from cellcircuit.core import AdlerParams, adler_field, integrate_field_qss
from cellcircuit.viz import phase_portrait, overlay_trajectory
from _common import save


def main():
    params = AdlerParams()  # canonical defaults

    def field_fn(x1, x2):
        return adler_field(0.0, (x1, x2), params)

    ax = phase_portrait(
        field_fn,
        x1_range=(-0.02, 1),
        x2_range=(-0.05, 3.0),
        n=35,
        title="Adler Fig 1E — phase portrait",
    )

    initial_conditions = [
        ((0.3, 0.5), "tab:blue"),
        ((0.05, 0.5), "tab:red"),
        ((0.2, 0), "darkgreen"),
    ]
    for ic, color in initial_conditions:
        t, x1, x2 = integrate_field_qss(adler_field, ic, t_span=(0, 30),
                                        params=params, n_points=400)
        overlay_trajectory(ax, t, x1, x2, color=color)

    path = save(ax.figure, "adler_fig1e_phase")
    print(f"Saved: {path}")


if __name__ == "__main__":
    main()

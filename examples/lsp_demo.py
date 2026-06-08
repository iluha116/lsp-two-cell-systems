"""L-S-P demo: all six pairwise 2-cell circuits side-by-side.

For each of {LL, LS, LP, SS, SP, PP}:
  1. Build the PairCircuit with default Adler interaction parameters.
  2. Draw the phase portrait (streamplot of the injected RHS).
  3. Find fixed points and classify stability.
  4. Overlay fixed-point markers + a representative trajectory.

This is exactly the systematic loop you described in the brief: iterate over
the six pairs, identify which produce stable phase portraits, and visualise
the comparison with independent axes per panel.
"""

from __future__ import annotations

import numpy as np

from cellcircuit.core import AdlerParams, integrate_field_qss
from cellcircuit.lsp import build_all_pairs
from cellcircuit.analysis import find_fixed_points, classify
from cellcircuit.viz import phase_portrait, mark_fixed_points, overlay_trajectory, faceted_grid
from _figures_common import save


def main():
    params = AdlerParams()

    summary = []
    panels = []

    for name, circuit in build_all_pairs(params):
        # Find + classify fixed points before drawing so we can title the panel.
        rhs_for_analysis = circuit.rhs
        fps = find_fixed_points(rhs_for_analysis, bounds=((0.0, 1.5), (0.0, 4.0)), n_grid=6)
        reports, regime = classify(rhs_for_analysis, fps)
        summary.append((name, regime, len(fps)))

        def draw(ax, _circuit=circuit, _reports=reports, _name=name, _regime=regime):
            phase_portrait(
                lambda a, b, c=_circuit: c.rhs(0.0, (a, b)),
                ax=ax, x1_range=(-0.02, 1.2), x2_range=(-0.02, 3.5), n=28,
            )
            mark_fixed_points(ax, _reports)
            # Drop a single test trajectory from a representative IC.
            t, x1, x2 = integrate_field_qss(
                lambda t_, y_, _c=_circuit: _c.rhs(t_, y_),
                (0.3, 0.5), t_span=(0, 30), n_points=300,
            )
            overlay_trajectory(ax, t, x1, x2, color="tab:blue", linewidth=1.5)
            ax.set_title(f"{_name}: {_regime}")

        panels.append((name, draw))

    fig = faceted_grid(
        panels,
        n_cols=3,
        panel_size=(3.4, 3.4),
        suptitle="L-S-P expansion — six pairwise 2-cell circuits",
    )
    path = save(fig, "lsp_six_pairs")
    print(f"Saved: {path}")

    print("\nRegime summary:")
    for name, regime, n_fp in summary:
        print(f"  {name}: {regime}  ({n_fp} fixed points)")


if __name__ == "__main__":
    main()

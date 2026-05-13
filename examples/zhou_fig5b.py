"""Reproduce Zhou Fig 5B: the dimensionless skeleton.

This is byte-identical to Adler Fig 1E modulo plot ranges (the notebook
uses x1 ∈ [-0.02, 0.7], x2 ∈ [-0.02, 3]). Demonstrates that the dimensionless
``f`` is shared between the two notebooks.
"""

from __future__ import annotations

from cellcircuit.core import AdlerParams, adler_field
from cellcircuit.viz import phase_portrait
from _common import save


def main():
    params = AdlerParams()  # same defaults as Adler Fig 1E

    ax = phase_portrait(
        lambda a, b: adler_field(0.0, (a, b), params),
        x1_range=(-0.02, 0.7), x2_range=(-0.02, 3.0), n=35,
        title="Zhou Fig 5B — dimensionless phase portrait",
    )
    path = save(ax.figure, "zhou_fig5b")
    print(f"Saved: {path}")


if __name__ == "__main__":
    main()


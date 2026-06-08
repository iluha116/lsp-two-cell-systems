"""Reproduce Zhou Fig 5B: the dimensionless skeleton.

This is byte-identical to Adler Fig 1E modulo plot ranges (the notebook
uses x1 ∈ [-0.02, 0.7], x2 ∈ [-0.02, 3]). Demonstrates that the dimensionless
``f`` is shared between the two notebooks.
"""

from __future__ import annotations

from cellcircuit.core import AdlerParams
from cellcircuit.lsp import PairCircuit
from cellcircuit.viz import phase_portrait
from _figures_common import save
from cellcircuit.lsp import Stable
import numpy as np

from core import ZhouParams
from core.params import zhou_to_adler


def main():
    params = ZhouParams()  # same defaults as Adler Fig 1E
    params = zhou_to_adler(params)
    cell1 = Stable(lam=params.lam1)
    cell2 = Stable(lam=params.lam2, carrying=np.inf)
    circuit = PairCircuit(cell1, cell2, params)

    # 2. Wrap the class RHS method for the streamplot
    def field_fn(x1, x2):
        return circuit.rhs(0.0, (x1, x2))
    # ax = phase_portrait(field_fn,
    #     x1_range=(-0.02, 0.7), x2_range=(-0.02, 3.0), n=35,
    #     title="Zhou Fig 5B — dimensionless phase portrait",
    # )
    ax = phase_portrait(field_fn,
                        x1_range=(-0.02, 0.7), x2_range=(-0.02, 3000.0), n=35,  # Increased from 3.0 to 12.0
                        title="Real Fibroblast-Macrophage Phase Portrait",
                        )
    path = save(ax.figure, "zhou_fig5b")
    print(f"Saved: {path}")


if __name__ == "__main__":
    main()


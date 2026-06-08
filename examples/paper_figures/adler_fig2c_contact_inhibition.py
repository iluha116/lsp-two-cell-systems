"""Reproduce Adler Fig 2C: side-by-side NoCC vs CC phase portraits.

Now implemented using the generalized L-S-P PairCircuit.

NoCC params: ω=-1, θ=-1, α21=1, α12=1, β12=3, β11=0, μ=1, λ1=4, λ2=4
CC params:   ω=0, θ=0,  α21=0.01, α12=0.01, β12=10, β11=0, μ=1, λ1=4, λ2=4
"""

from __future__ import annotations

import numpy as np
from cellcircuit.core import AdlerParams
from cellcircuit.lsp import PairCircuit, Stable
from cellcircuit.viz import phase_portrait, faceted_grid
from _figures_common import save


def main():
    nocc_params = AdlerParams(omega=-1, theta=-1, alpha21=1.0, alpha12=1.0,
                              beta12=3.0, beta11=0.0, mu=1.0, lam1=4.0, lam2=4.0)
    cc_params = AdlerParams(omega=0, theta=0, alpha21=0.01, alpha12=0.01,
                            beta12=10.0, beta11=0.0, mu=1.0, lam1=4.0, lam2=4.0)

    # --- Build the NoCC Circuit ---
    # Both cells lack carrying capacity (carrying -> infinity)
    nocc_cell1 = Stable(lam=nocc_params.lam1, carrying=np.inf)
    nocc_cell2 = Stable(lam=nocc_params.lam2, carrying=np.inf)
    nocc_circuit = PairCircuit(nocc_cell1, nocc_cell2, nocc_params)

    # --- Build the CC Circuit ---
    # Both cells are contact-inhibited (carrying = 1.0)
    cc_cell1 = Stable(lam=cc_params.lam1, carrying=1.0)
    cc_cell2 = Stable(lam=cc_params.lam2, carrying=1.0)
    cc_circuit = PairCircuit(cc_cell1, cc_cell2, cc_params)

    def panel_nocc(ax):
        phase_portrait(
            lambda a, b: nocc_circuit.rhs(0.0, (a, b)),
            ax=ax, x1_range=(-0.01, 1.0), x2_range=(-0.01, 1.0), n=30,
        )

    def panel_cc(ax):
        phase_portrait(
            lambda a, b: cc_circuit.rhs(0.0, (a, b)),
            ax=ax, x1_range=(-0.01, 1.0), x2_range=(-0.01, 1.0), n=30,
        )

    fig = faceted_grid(
        [
            ("Fig 2C: NoCC — no contact inhibition", panel_nocc),
            ("Fig 2C: CC — both cells contact-inhibited", panel_cc),
        ],
        n_cols=2,
        suptitle="Adler Fig 2C — contact-inhibition variants",
    )

    path = save(fig, "adler_fig2c_contact_inhibition")
    print(f"Saved: {path}")


if __name__ == "__main__":
    main()
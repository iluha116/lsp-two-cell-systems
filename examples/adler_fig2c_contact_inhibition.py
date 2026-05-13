"""Reproduce Adler Fig 2C: side-by-side NoCC vs CC phase portraits.

Uses the faceted-grid utility with independent axes per panel.

NoCC params (from notebook): ω=-1, θ=-1, α21=1, α12=1, β12=3, β11=0, μ=1, λ1=4, λ2=4
CC   params:                 ω=0, θ=0,  α21=0.01, α12=0.01, β12=10, β11=0, μ=1, λ1=4, λ2=4
"""

from __future__ import annotations

from cellcircuit.core import AdlerParams, adler_field_nocc, adler_field_cc
from cellcircuit.viz import phase_portrait, faceted_grid
from _common import save


def main():
    nocc_params = AdlerParams(omega=-1, theta=-1, alpha21=1.0, alpha12=1.0,
                              beta12=3.0, beta11=0.0, mu=1.0, lam1=4.0, lam2=4.0)
    cc_params = AdlerParams(omega=0, theta=0, alpha21=0.01, alpha12=0.01,
                            beta12=10.0, beta11=0.0, mu=1.0, lam1=4.0, lam2=4.0)

    def panel_nocc(ax):
        phase_portrait(
            lambda a, b: adler_field_nocc(0.0, (a, b), nocc_params),
            ax=ax, x1_range=(-0.01, 1.0), x2_range=(-0.01, 1.0), n=30,
        )

    def panel_cc(ax):
        phase_portrait(
            lambda a, b: adler_field_cc(0.0, (a, b), cc_params),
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

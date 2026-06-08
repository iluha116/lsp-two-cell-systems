"""Reproduce Adler Fig 3B / S4: regime-classification heatmap from a 1-D
parameter sweep.

Now implemented using the generalized L-S-P PairCircuit.

Sweeps each of {α21, β12, β11} over a decade in log-space (10^p · base for
p ∈ [-1.5, 1.5]) and classifies the steady-state regime (OFF / ON / ON-OFF /
UNSTABLE) using the analysis layer.
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt

from cellcircuit.core import AdlerParams
from cellcircuit.lsp import PairCircuit, Stable
from cellcircuit.analysis import screen_parameter
from _figures_common import save


REGIME_COLORS = {
    "OFF": "#cccccc",
    "ON": "#5cb3ff",
    "ON-OFF": "#ffcc33",
    "AXIS-ONLY": "#aa88dd",
    "UNSTABLE": "#ff5566",
}


def main():
    base = AdlerParams(omega=0, theta=-1, alpha21=15.02, alpha12=0.001,
                       beta12=0.35, beta11=4.42, mu=1.0, lam1=8.0, lam2=8.0)

    def rhs_factory(p):
        # 1. Build the circuit dynamically for whatever parameter set `p` the sweep is currently testing.
        # Canonical topology: contact inhibition on x1 only.
        cell1 = Stable(lam=p.lam1, carrying=1.0)
        cell2 = Stable(lam=p.lam2, carrying=np.inf)
        circuit = PairCircuit(cell1, cell2, p)

        def rhs(t, y, _args=None):
            # 2. Return the RHS of the newly built circuit
            return circuit.rhs(t, y)
        return rhs

    exponents = np.linspace(-1.5, 1.5, 25)
    sweep_targets = {
        "alpha21": (base.alpha21 * 10.0 ** exponents),
        "beta12": (base.beta12 * 10.0 ** exponents),
        "beta11": (base.beta11 * 10.0 ** exponents),
    }

    fig, axes = plt.subplots(1, 3, figsize=(11, 3.2))
    for ax, (param_name, values) in zip(axes, sweep_targets.items()):
        result = screen_parameter(
            rhs_factory, base,
            sweeps={param_name: values},
            bounds=((0.0, 1.0), (0.0, 6.0)),
            n_grid=4,
        )
        # Bar of colored cells per regime
        for i, (val, regime) in enumerate(zip(values, result.regimes)):
            ax.axvspan(exponents[i] - (exponents[1] - exponents[0]) / 2.0,
                       exponents[i] + (exponents[1] - exponents[0]) / 2.0,
                       color=REGIME_COLORS.get(regime, "white"),
                       alpha=0.85, lw=0)
        ax.set_xlim(exponents[0], exponents[-1])
        ax.set_ylim(0, 1)
        ax.set_yticks([])
        ax.set_xlabel(f"log10({param_name}/base)")
        ax.set_title(f"sweep on {param_name}")

    # Manual legend
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in REGIME_COLORS.values()]
    fig.legend(handles, list(REGIME_COLORS.keys()),
               ncol=len(REGIME_COLORS), loc="lower center",
               bbox_to_anchor=(0.5, -0.04))
    fig.suptitle("Adler Fig 3B / S4 — single-parameter regime sweeps")
    fig.tight_layout()

    path = save(fig, "adler_fig3b_bifurcation")
    print(f"Saved: {path}")


if __name__ == "__main__":
    main()
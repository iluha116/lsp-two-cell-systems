"""Combinatorial topology screening over the L-S-P pairs.

For each of the six pairs, walks the 144-point Adler interaction grid and
records the regime label per topology. Prints a tidy table at the end so
you can see which (pair, topology) combinations yield ON / ON-OFF / etc.

This is the screening pipeline you described: a systematic loop to identify
which topologies lead to stable phase diagrams across the cell-type pairs.
"""

import numpy as np
import matplotlib.pyplot as plt
from collections import Counter

from cellcircuit.core import AdlerParams, sample_plausible_parameters
from cellcircuit.lsp import CATALOG, PairCircuit
from cellcircuit.analysis import find_fixed_points, classify
from cellcircuit.topologies import enumerate_topologies
from _common import save, get_plot_folder
import json
from topologies import plot_topology_grid
from dataclasses import asdict

def screen_one_pair_dual_robustness(pair_name: str, factory, base: AdlerParams, n_samples: int = 5) -> list:
    """Tracks both ON and ON-OFF hits for all topologies."""
    cell1, cell2 = factory()
    results = []

    # We yield the spec along with the results so we know exactly how to draw it later
    for spec in enumerate_topologies(base):
        on_off_hits = 0
        on_hits = 0

        for _ in range(n_samples):
            test_params = sample_plausible_parameters(spec.params)
            circuit = PairCircuit(cell1=cell1, cell2=cell2, params=test_params)

            try:
                fps = find_fixed_points(circuit.rhs,
                                        bounds=((0.0, 2.0), (0.0, 25.0)),
                                        n_grid=8)
                _reports, regime = classify(circuit.rhs, fps)
            except Exception:
                regime = "ERROR"

            if regime == "ON-OFF":
                on_off_hits += 1
            elif regime == "ON":
                on_hits += 1

        results.append({
            "spec": asdict(spec),
            "on_off_hits": on_off_hits,
            "on_hits": on_hits,
            "samples": n_samples
        })

    return results





def main():
    today_plots_folder = get_plot_folder()
    base = AdlerParams()
    n_samples = 100
    link = "SS"
    # link = "LL"
    factory = CATALOG[link]

    print(f"Screening pair SS across 144 topologies ({n_samples} samples each) ...")
    print("This will take a few minutes. Computing...")
    results_file_name = f"{today_plots_folder}/topology_screen_results_n_{n_samples}.json"
    # results = screen_one_pair_dual_robustness(link, factory, base, n_samples)
    # with open(results_file_name, "w") as outfile:
    #     json.dump(results, outfile, indent=4)
    # print("Screening complete. Drawing the 12x12 visual matrix...")
    with open(results_file_name, "r") as infile:
        results = json.load(infile)
    fig = plot_topology_grid(results, n_samples)
    path = save(fig, f"topology_144_grid_nx_{link}")
    print(f"\nGrid saved to: {path}")


if __name__ == "__main__":
    main()
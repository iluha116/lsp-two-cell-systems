"""Combinatorial topology screening over the L-S-P pairs.

For each of the six pairs, walks the 144-point Adler interaction grid and
records the regime label per topology. Prints a tidy table at the end so
you can see which (pair, topology) combinations yield ON / ON-OFF / etc.

This is the screening pipeline you described: a systematic loop to identify
which topologies lead to stable phase diagrams across the cell-type pairs.
"""
from analysis.stability import ON_AND_ON_OFF, ON, UNSTABLE, ON_OFF
from cellcircuit.core import AdlerParams, sample_plausible_parameters
from cellcircuit.lsp import CATALOG, PairCircuit
from cellcircuit.analysis import find_fixed_points, classify
from _common import save, get_plot_folder
import json

from topologies import plot_simulated_topology_grid
from theoretical_topologies_categorization import THEORETICAL_TOPOLOGIES, OBSERVED_MF_TOPOLOGY
from topologies.enumerate import SS_topology_name_to_spec, TopologySpec, get_topology_grid_coordinates, sort_results

from multiprocessing import Pool

from topologies.simulations import simulate_one_spec, get_simulation_regime
from topologies.topologies_visualization import plot_theoretical_topology_grid


def screen_one_pair_dual_robustness(
    pair_name: str,
    factory,
    base: AdlerParams,
    n_samples: int = 5,
):
    cell1, cell2, enumerate_func = factory()

    specs = list(enumerate_func())

    with Pool() as pool:
        results = pool.map(
            simulate_one_spec,
            [
                (spec, cell1, cell2, n_samples)
                for spec in specs
            ]
        )

    return sort_results(results)


def run_single_sample(args):
    spec, cell1, cell2 = args

    test_params = sample_plausible_parameters(spec.params)

    circuit = PairCircuit(cell1=cell1, cell2=cell2, params=test_params)

    try:
        fps = find_fixed_points(
            circuit.rhs,
            bounds=((0.0, 2.0), (0.0, 25.0)),
            n_grid=8,
        )
        _reports, regime = classify(circuit.rhs, fps)
    except Exception:
        regime = "ERROR"

    return regime






def compare_simulated_results_to_theoretical(simulated_results):
    new_topologies_categorization = {}
    total_mislabeled = 0
    for result in simulated_results:
        name = result["spec"]['name']
        regime = get_simulation_regime(result)
        new_topologies_categorization[name] = regime
    for topology in THEORETICAL_TOPOLOGIES:
        topology_name = topology["spec"]["name"]
        theoretical_topology_regime = topology["spec"]['regime']
        simulated_topology_regime = new_topologies_categorization[topology_name]
        if theoretical_topology_regime != simulated_topology_regime:
            print(f"for topology {topology_name} \n theoretical - {theoretical_topology_regime} "
                  f"is not equal to simulated {simulated_topology_regime}")
            total_mislabeled+=1
    print(f"total mislabeled topologies - {total_mislabeled} / {len(THEORETICAL_TOPOLOGIES)}")


def main():
    today_plots_folder = get_plot_folder()
    base = AdlerParams()
    n_samples = 100
    link = "SS"
    # link = "LL"
    factory = CATALOG[link]

    print(f"Screening pair {link} across 144 topologies ({n_samples} samples each) ...")
    print("This will take a few minutes. Computing...")
    results_file_name = f"{today_plots_folder}/topology_screen_results_n_{n_samples}_{link}.json"
    # results = screen_one_pair_dual_robustness(link, factory, base, n_samples)
    # with open(results_file_name, "w") as outfile:
    #     json.dump(results, outfile, indent=4)
    # print("Screening complete. Drawing the 12x12 visual matrix...")
    with open(results_file_name, "r") as infile:
        results = json.load(infile)

    compare_simulated_results_to_theoretical(results)

    fig = plot_simulated_topology_grid(results, n_samples)
    path = save(fig, f"simulated_topology_{len(results)}_grid_nx_{link}")
    print(f"\nsimulated Grid saved to: {path}")
    fig = plot_theoretical_topology_grid(THEORETICAL_TOPOLOGIES, n_samples)
    path = save(fig, f"theoretical_topology_{len(THEORETICAL_TOPOLOGIES)}_grid_nx_{link}")
    print(f"\ntheoretical Grid saved to: {path}")


if __name__ == "__main__":
    main()
    # cell1,cell2,factory = CATALOG["SS"]()
    # mf_spec = SS_topology_name_to_spec(OBSERVED_MF_TOPOLOGY)
    # result = simulate_single_topology(mf_spec, cell1, cell2, 100, n_processes=1)
    #
    # print(result)

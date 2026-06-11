"""Combinatorial topology screening over the L-S-P pairs.

For each of the six pairs, walks the 144-point Adler interaction grid and
records the regime label per topology. Prints a tidy table at the end so
you can see which (pair, topology) combinations yield ON / ON-OFF / etc.

This is the screening pipeline you described: a systematic loop to identify
which topologies lead to stable phase diagrams across the cell-type pairs.
"""

import json
from dataclasses import asdict
from multiprocessing import Pool, cpu_count
from typing import Callable

import numpy as np

from _common import get_plot_folder
from analysis.stability import ON_AND_ON_OFF, ON, ON_OFF, UNSTABLE
from cellcircuit.analysis import find_fixed_points, classify
from cellcircuit.lsp import CATALOG
from cellcircuit.lsp import PairCircuit
from core.params import BaseParams
from topologies.theoretical_topologies_categorization import THEORETICAL_TOPOLOGIES
from topologies import TopologySpec, TopologyEnumerator
from topologies.simulations import get_simulation_regime
from viz import plot_phase_diagram
from viz.topologies_visualization import plot_theoretical_topology_grid, plot_simulated_topology_grid

try:
    from typing import TypeAlias
except ImportError:
    from typing_extensions import TypeAlias # For Python 3.9 and older


def simulate_one_spec(args:tuple[
    TopologySpec,
    Callable[[BaseParams], PairCircuit],
    Callable[[BaseParams], BaseParams],
    int,
    bool
]):
    spec, circuit_constructor, parameters_sampler, n_samples, plot_simulations = args

    on_and_on_off_hits = 0
    on_off_hits = 0
    on_hits = 0

    for _ in range(n_samples):
        test_params = parameters_sampler(spec.params)
        circuit = circuit_constructor(test_params)
        if plot_simulations:
            ax = plot_phase_diagram(circuit, title=f"{spec.name} (S-S Topology) — phase portrait")
            ax.figure.show()
        try:
            fps = find_fixed_points(
                circuit.rhs,
                bounds=((0.0, 2.0), (0.0, 25.0)),
                n_grid=8,
            )
            _reports, regime = classify(circuit.rhs, fps)
        except Exception:
            regime = "ERROR"

        if regime == ON_AND_ON_OFF:
            on_and_on_off_hits += 1
        elif regime == ON:
            on_hits += 1
        elif regime == ON_OFF:
            on_off_hits += 1

    return {
        "spec": asdict(spec),
        "on_and_on_off_hits": on_and_on_off_hits,
        "on_off_hits": on_off_hits,
        "on_hits": on_hits,
        "samples": n_samples,
    }

def screen_one_pair_dual_robustness(
    circuit_constructor: Callable[[BaseParams], PairCircuit],
    enumerator: TopologyEnumerator,
    parameters_sampler: Callable[[BaseParams], BaseParams],
    n_samples: int = 5,
    with_pool = True,
    plot_simulations: bool = False,
):

    specs = list(enumerator.enumerate_topologies())
    if with_pool:
        with Pool(processes=cpu_count()-1) as pool:
            results = pool.map(
                simulate_one_spec,
                [
                    (spec, circuit_constructor, parameters_sampler, n_samples, plot_simulations)
                    for spec in specs
                ]
            )
    else:
        results = [
                simulate_one_spec((spec, circuit_constructor, parameters_sampler, n_samples, plot_simulations))
                for spec in specs
            ]

    return enumerator.sort_results(results)



def get_mismatched_topologies_simulated_results_to_theoretical(simulated_results, enumerator:TopologyEnumerator):

    new_topologies_categorization = {}
    total_mislabeled = 0
    mismatches = {}
    for result in simulated_results:
        name = result["spec"]['name']
        regime = get_simulation_regime(result)
        new_topologies_categorization[name] = regime
    regimes = [ON, ON_AND_ON_OFF, UNSTABLE]
    mismatch_count = np.zeros((len(regimes), len(regimes)))
    for topology in THEORETICAL_TOPOLOGIES:
        topology_name = topology["spec"]["name"]
        params = enumerator.name_to_params_dict(topology_name)
        # if not ((params["b22"] > 0 and params["a12"] > 0) or ( params["b22"] > 0 and params["theta"] == -1)):
        if True:

            theoretical_topology_regime = topology["spec"]['regime']
            simulated_topology_regime = new_topologies_categorization[topology_name]
            theoretical_regime = topology["spec"]['regime']
            simulated_index = [index for index, regime in enumerate(regimes) if simulated_topology_regime == regime][0]
            theoretical_index = [index for index, regime in enumerate(regimes) if theoretical_regime == regime][0]
            mismatch_count[simulated_index, theoretical_index] += 1
            if theoretical_topology_regime != simulated_topology_regime:
                print(f"for topology {topology_name} \n theoretical - {theoretical_topology_regime} "
                      f"is not equal to simulated {simulated_topology_regime}")
                total_mislabeled+=1
                mismatches[topology_name] = {
                    "theoretical": theoretical_topology_regime,
                    "simulated": simulated_topology_regime,
                }

    print(mismatch_count)
    # for regime in enumerate(regimes):
    print(f"total mislabeled topologies - {total_mislabeled} / {len(THEORETICAL_TOPOLOGIES)}")
    return mismatches


def filters_to_filename(filters: dict|None) -> str:
    """Convert filter dictionary to safe filename string.

    Example: {'b22': '>0', 'a12': '>0'} -> 'b22_gt0_a12_gt0'
    """
    if filters is None:
        return ""
    parts = []
    for key, value in sorted(filters.items()):
        # Replace operator symbols with text
        value_str = str(value).replace('>', 'gt').replace('<', 'lt').replace('=', 'eq')
        parts.append(f"{key}_{value_str}")
    return '_'.join(parts)
def main(n_samples, link):
    today_plots_folder = get_plot_folder()
    circuit_constructor, enumerator, parameters_sampler, draw_circuit_network_fn = CATALOG[link]()

    print(f"Screening pair {link} across 144 topologies ({n_samples} samples each) ...")
    print("This will take a few minutes. Computing...")

    results_file_name = f"{today_plots_folder}/topology_screen_results_n_{n_samples}_{link}.json"
    # results = screen_one_pair_dual_robustness(circuit_constructor, enumerator, parameters_sampler, n_samples, with_pool=False)
    # with open(results_file_name, "w") as outfile:
    #     json.dump(results, outfile, indent=4)
    # print("Screening complete. Drawing the 12x12 visual matrix...")
    filters = None
    filters = {
        'b22': '>0',
        'a12': '>0',
    }
    with open(results_file_name, "r") as infile:
        results = enumerator.sort_results(json.load(infile))
        # results = [result for result in results if result['spec']['descriptor']['b22'] > 0 and result['spec']['descriptor']['a12'] > 0]

        # results = [result for result in results if result not in enumerator.filter_results(results, filters)]
        print()



    # 1. Plot and save simulated topology
    mismatches = None
    if link =="SS":
        mismatches = get_mismatched_topologies_simulated_results_to_theoretical(results, enumerator)
    results = [result for result in results if result['spec']['name'] in mismatches.keys()]
    fig_sim = plot_simulated_topology_grid(results, enumerator, draw_circuit_network_fn, n_samples)
    fig_filename_sim = f"{today_plots_folder}/simulated_topology_{len(results)}_grid_nx_{link}_{filters_to_filename(filters)}.pdf"

    # Save explicitly using the specific figure object
    fig_sim.savefig(fig_filename_sim, bbox_inches='tight')
    print(f"\nsimulated Grid saved to: {fig_filename_sim}")

    # 2. Plot and save theoretical topology
    if link =="SS":
        # theoretical_filtered  = [result for result in THEORETICAL_TOPOLOGIES if result not in enumerator.filter_results(THEORETICAL_TOPOLOGIES, filters)]
        theoretical_filtered = [result for result in THEORETICAL_TOPOLOGIES if result['spec']['name'] in mismatches.keys()]
        # filters = {
        #     'b22': '>0',
        #     'theta': -1,
        # }
        # theoretical_filtered = [result for result in THEORETICAL_TOPOLOGIES if result in enumerator.filter_results(THEORETICAL_TOPOLOGIES, filters)]
        fig_theo = plot_theoretical_topology_grid(theoretical_filtered, enumerator=enumerator,
                                                  draw_circuit_network=draw_circuit_network_fn, n_samples=n_samples)
        fig_filename_theo = f"{today_plots_folder}/theoretical_topology_{len(theoretical_filtered)}_grid_nx_{link}_{filters_to_filename(filters)}.pdf"

        # Save explicitly using the specific figure object
        fig_theo.savefig(fig_filename_theo, bbox_inches='tight')
        print(f"\ntheoretical Grid saved to: {fig_filename_theo}")



def plot_single_topology_simulations(n_samples:int, link:str, topology_name:str):
    # today_plots_folder = get_plot_folder()
    circuit_constructor, enumerator, parameters_sampler, draw_circuit_network_fn = CATALOG[link]()
    # results_file_name = f"{today_plots_folder}/topology_screen_results_n_{n_samples}_{link}.json"
    # with open(results_file_name, "r") as infile:
    #     results = json.load(infile)
    mf_spec = enumerator.name_to_spec(topology_name)
    plot_simulations = True
    result = simulate_one_spec((mf_spec,circuit_constructor, parameters_sampler, n_samples, plot_simulations))

    print(result)


if __name__ == "__main__":
    n_samples = 100
    link = "SS"
    # link = "LL"
    main(n_samples, link)
    # plot_single_topology_simulations(n_samples, link,OBSERVED_MF_TOPOLOGY)
    # plot_single_topology_simulations(n_samples, link, "w0_t0_a121_a210_b111_b221")
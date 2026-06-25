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
from typing import Callable, Type, Optional, List, Any

import numpy as np

from _common import get_plot_folder
from analysis.stability import ON_AND_ON_OFF, ON, ON_OFF, UNSTABLE, RegimeType, ERROR, StabilityReport, \
    serialize_report
from cellcircuit.analysis import find_fixed_points, classify
from cellcircuit.lsp import CATALOG
from cellcircuit.lsp import PairCircuit,CellType
from core.params import BaseParams, AdlerParams
from lsp import Stable
from lsp.pair import SSCircuit
from topologies.theoretical_topologies_categorization import THEORETICAL_TOPOLOGIES
from topologies import TopologySpec, TopologyEnumerator
from topologies.simulations import get_simulation_regime
from viz import plot_phase_diagram
from viz.topologies_visualization import plot_theoretical_topology_grid, plot_simulated_topology_grid

try:
    from typing import TypeAlias
except ImportError:
    from typing_extensions import TypeAlias # For Python 3.9 and older

def run_simulation(params:BaseParams, plot_simulations:bool,circuit_constructor:tuple[Type[PairCircuit], CellType,CellType], topology_name:str) -> tuple[RegimeType,list[StabilityReport]]:
    cell_circuit_class, c1, c2 = circuit_constructor
    circuit = cell_circuit_class(c1, c2, params)
    x1_range = (-0.1, 2.1)
    x2_range = (-0.1, 4.1)
    if plot_simulations:
        params_rounded = {
            k[:1] + k[-2:]: round(v, 2) if isinstance(v, float) else v
            for k, v in params.to_dict().items()
        }
        params_dict = params.to_dict()
        a12 = round(params_dict['alpha12'], 2)
        b22= round(params_dict['beta22'], 2)
        lam2= round(params_dict['lam2'], 2)
        denom = round(a12-b22*lam2, 2)
        title = (f"{topology_name}\n a12={a12} b22={b22} lam2={lam2} "
                 f"denominator = {denom}")
        ax = plot_phase_diagram(circuit,
                                title = title,
                                # title=f"{json.dumps(params_rounded)}",
                                x1_range=x1_range, x2_range=x2_range)
        ax.figure.show()
    try:
        fps = find_fixed_points(
            circuit.rhs,
            bounds=(x1_range, x2_range),
            n_grid=8,
        )
        _reports, regime = classify(circuit.rhs, fps)
    except Exception:
        regime = ERROR
        _reports = []
    # if regime == ON_AND_ON_OFF:
    params_str = (f"AdlerParams(omega={params.omega}, theta={params.theta}, alpha21={params.alpha21},"
                  f" alpha12={params.alpha12}, beta12={params.beta12}, beta11={params.beta11}, beta22={params.beta22}, mu={params.mu}, lam1={params.lam1},lam2={params.lam2}), ")
    print(params_str)
    return  regime, _reports
def simulate_one_spec(args:tuple[
    TopologySpec,
    tuple[Type[PairCircuit], CellType,CellType],
    Callable[[BaseParams], BaseParams],
    int,
    bool
]):
    on_params=[]
    on_and_on_off_params=[]
    spec, circuit_constructor, parameters_sampler, n_samples, plot_simulations = args

    on_and_on_off_hits = 0
    on_off_hits = 0
    on_hits = 0

    for _ in range(n_samples):
        test_params = parameters_sampler(spec.params)
        regime,reports = run_simulation(test_params, plot_simulations,circuit_constructor, spec.name)
        serialized_reports = [serialize_report(report) for report in reports]
        result_to_save = {"params":json.dumps(test_params.to_dict()), "points":json.dumps(serialized_reports)}
        if regime == ON_AND_ON_OFF:
            on_and_on_off_hits += 1
            on_and_on_off_params.append(result_to_save)
        elif regime == ON:
            on_hits += 1
            on_params.append(result_to_save)
        elif regime == ON_OFF:
            on_off_hits += 1
    return {
        "spec": asdict(spec),
        "on_and_on_off_hits": on_and_on_off_hits,
        "on_off_hits": on_off_hits,
        "on_hits": on_hits,
        "samples": n_samples,
        "on_params":on_params,
        "on_and_on_off_params": on_and_on_off_params,
    }

def screen_one_pair_dual_robustness(
    circuit_constructor: tuple[Type[PairCircuit], CellType,CellType],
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
        # if ( params["b22"] > 0 and params["a12"] > 0):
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
    # for capacities in [(1.0,1.0),(1.0,np.inf),(np.inf,np.inf)]:
    for capacities in [(1,np.inf)]:
        cc1,cc2 = capacities

        circuit_constructor, enumerator, parameters_sampler, draw_circuit_network_fn = CATALOG[link](cc1,cc2)

        print(f"Screening pair {link} across 144 topologies ({n_samples} samples each) for carrying capacities = {cc1,cc2}...")
        print("This will take a few minutes. Computing...")

        results_file_name = f"{today_plots_folder}/topology_screen_results_n_{n_samples}_{link}_cc1_{cc1}_cc2_{cc2}_base.json"
        # results = screen_one_pair_dual_robustness(circuit_constructor, enumerator, parameters_sampler, n_samples, with_pool=True)
        # with open(results_file_name, "w") as outfile:
        #     json.dump(results, outfile, indent=4)
        # print("Screening complete. Drawing the 12x12 visual matrix...")
        filters = {}
        # filters = {
        #     'theta':'<1',
        #     'omega':'<1'
        # }
        with open(results_file_name, "r") as infile:
            results = json.load(infile)
            # results = [result for result in results if result['spec']['descriptor']['b22'] > 0 and result['spec']['descriptor']['a12'] > 0]

            results = enumerator.filter_results(results, filters)
            print()



        # 1. Plot and save simulated topology

        mismatches = None
        is_similar_to_theoretical = link =="SS" and cc1 == 1.0 and cc2 == np.inf
        if is_similar_to_theoretical:
            mismatches = get_mismatched_topologies_simulated_results_to_theoretical(results, enumerator)
            results = [result for result in results if result['spec']['name'] in mismatches.keys()]
        analyze_stable_params(results)
        fig_sim = plot_simulated_topology_grid(results, enumerator, draw_circuit_network_fn, n_samples)
        fig_filename_sim = f"{today_plots_folder}/simulated_topology_{len(results)}_grid_nx_{link}_{filters_to_filename(filters)}_cc1_{cc1}_cc2_{cc2}.pdf"

        # Save explicitly using the specific figure object
        fig_sim.savefig(fig_filename_sim, bbox_inches='tight')
        print(f"\nsimulated Grid saved to: {fig_filename_sim}")

        # 2. Plot and save theoretical topology
        if is_similar_to_theoretical:
            theoretical_filtered  = enumerator.filter_results(THEORETICAL_TOPOLOGIES, filters)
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
    c1= np.inf
    c2 = np.inf
    circuit_constructor, enumerator, parameters_sampler, draw_circuit_network_fn = CATALOG[link](c1,c2)
    # results_file_name = f"{today_plots_folder}/topology_screen_results_n_{n_samples}_{link}.json"
    # with open(results_file_name, "r") as infile:
    #     results = json.load(infile)
    mf_spec = enumerator.name_to_spec(topology_name)
    plot_simulations = True
    result = simulate_one_spec((mf_spec,circuit_constructor, parameters_sampler, n_samples, plot_simulations))

    print(result)

def get_grid_with_given_params():
    params = AdlerParams(beta22=0)
    # params = AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=6.335761215405107, beta12=7.562347666430504,
    #             beta11=6.039423018255569, beta22=0.27147512601244644, mu=1.0, lam1=3.255309262004694,
    #             lam2=5.666772096742802),
    today_plots_folder = get_plot_folder()

    cc1, cc2 = (1,np.inf)

    circuit_constructor, enumerator, parameters_sampler, draw_circuit_network_fn = CATALOG[link](cc1, cc2)

    specs = list(enumerator.enumerate_topologies())

    results = [{'spec': {"name":spec.name,
        "regime":run_simulation(spec.params, plot_simulations=False,circuit_constructor=circuit_constructor, topology_name=spec.name)[0]
        }}
        for spec in specs
    ]

    fig_sim = plot_theoretical_topology_grid(results, enumerator, draw_circuit_network_fn, n_samples)
    fig_filename_sim = f"{today_plots_folder}/simulated_topology_{len(results)}_grid_nx_{link}_params_{json.dumps(params.to_dict())}.pdf"

    # Save explicitly using the specific figure object
    fig_sim.savefig(fig_filename_sim, bbox_inches='tight')
    print(f"\nsimulated Grid saved to: {fig_filename_sim}")

def plot_single_topology_simulations_params(link:str, topology_name:str, params):
    c1= 1
    c2 = np.inf
    circuit_constructor, enumerator, parameters_sampler, draw_circuit_network_fn = CATALOG[link](c1,c2)

    plot_simulations = True
    regime = run_simulation(params, plot_simulations=plot_simulations, circuit_constructor=circuit_constructor, topology_name=topology_name)
def analyze_stable_params(simulated_results):
    on_denominators = []
    on_and_on_off_denominators = []

    for result in simulated_results:
        topology_name = result["spec"]["name"]
        descriptor = result["spec"]["descriptor"]

        if descriptor["b22"] >0 and descriptor["a12"] > 0:
            # print("stability analysis for topologies with b22>0 and a12 > 0")
            # print(f"name - {topology_name}")
            if len(result["on_params"])>0 or len(result["on_and_on_off_params"]) > 0:
                if len(result["on_params"])>0:
                    # print("params for which the topology has on stable point:")
                    for params_str in result["on_params"]:
                        params = json.loads(params_str["params"])
                        denominator= params["alpha12"]-params["beta22"]*params["lam2"]
                        on_denominators.append(denominator)

                        plot_single_topology_simulations_params(link,topology_name, AdlerParams(**params))
                        # print(f"on stable for params  {params}, denominator = {denominator}")
                if len(result["on_and_on_off_params"]) > 0:
                    # print("params for which the topology has on and on-off stable points:")
                    for params_str in result["on_and_on_off_params"]:
                        params = json.loads(params_str["params"])

                        denominator = params["alpha12"] - params["beta22"] * params["lam2"]
                        on_and_on_off_denominators.append(denominator)

                        plot_single_topology_simulations_params(link,topology_name, AdlerParams(**params))
                        # print(f"on and on off stable for params {params}, denominator = {denominator}")
            # else:
            #     print("has no stable params")
    print(on_denominators)


    print(np.sum(np.array(on_denominators)>0)/len(on_denominators))
    print(on_and_on_off_denominators)
    print(np.sum(np.array(on_and_on_off_denominators)>0)/len(on_and_on_off_denominators))

if __name__ == "__main__":
    n_samples = 200
    link = "SS"
    # link = "LL"
    main(n_samples, link)
    # get_grid_with_given_params()
    # plot_single_topology_simulations(n_samples, link,OBSERVED_MF_TOPOLOGY)
    # plot_single_topology_simulations(n_samples, link, "w0_t0_a121_a210_b111_b221")
    # plot_single_topology_simulations(n_samples, link, "w+1_t0_a12s0_a21s0_a12x0_a21x1")
    # plot_single_topology_simulations(n_samples, link, "w+1_t-1_a120_a211_b110_b220")
    # plot_single_topology_simulations_params( link, "w0_t0_a121_a210_b111_b221",AdlerParams(beta22=0))

from analysis.stability import ON_AND_ON_OFF, ON, UNSTABLE, ON_OFF
from cellcircuit.core import AdlerParams, sample_plausible_parameters
from cellcircuit.lsp import PairCircuit
from cellcircuit.analysis import find_fixed_points, classify
from dataclasses import asdict

def get_simulation_regime(result):
    if result["on_and_on_off_hits"]> 0:
        return ON_AND_ON_OFF
    elif result["on_off_hits"] > 0:
        return ON_OFF
    # elif result["on_hits"] > 0:
    #     return ON
    else:
        return UNSTABLE

def simulate_one_spec(args):
    spec, cell1, cell2, n_samples = args

    on_and_on_off_hits = 0
    on_off_hits = 0
    on_hits = 0

    for _ in range(n_samples):
        test_params = sample_plausible_parameters(spec.params)

        circuit = PairCircuit(
            cell1=cell1,
            cell2=cell2,
            params=test_params
        )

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

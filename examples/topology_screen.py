"""Combinatorial topology screening over the L-S-P pairs.

For each of the six pairs, walks the 144-point Adler interaction grid and
records the regime label per topology. Prints a tidy table at the end so
you can see which (pair, topology) combinations yield ON / ON-OFF / etc.

This is the screening pipeline you described: a systematic loop to identify
which topologies lead to stable phase diagrams across the cell-type pairs.
"""

from __future__ import annotations

from collections import Counter, defaultdict

from cellcircuit.core import AdlerParams
from cellcircuit.lsp import CATALOG, PairCircuit
from cellcircuit.analysis import find_fixed_points, classify
from cellcircuit.topologies import enumerate_topologies


def screen_one_pair(pair_name: str, factory, base: AdlerParams) -> Counter:
    """Run the 144-topology sweep for one cell-type pair. Returns a regime
    counter."""
    counter: Counter = Counter()
    cell1, cell2 = factory()
    for spec in enumerate_topologies(base):
        circuit = PairCircuit(cell1=cell1, cell2=cell2, params=spec.params)
        try:
            fps = find_fixed_points(circuit.rhs,
                                    bounds=((0.0, 1.5), (0.0, 4.0)),
                                    n_grid=5)
            _reports, regime = classify(circuit.rhs, fps)
        except Exception:
            regime = "ERROR"
        counter[regime] += 1
    return counter


def main():
    base = AdlerParams()
    table: dict[str, Counter] = {}

    for pair_name, factory in CATALOG.items():
        print(f"Screening pair {pair_name} ...", flush=True)
        table[pair_name] = screen_one_pair(pair_name, factory, base)

    # Print the result table.
    regimes = sorted({r for c in table.values() for r in c})
    header = "pair  " + "  ".join(f"{r:>10s}" for r in regimes)
    print()
    print(header)
    print("-" * len(header))
    for pair, counter in table.items():
        row = f"{pair:>4s}  " + "  ".join(f"{counter.get(r, 0):>10d}" for r in regimes)
        print(row)


if __name__ == "__main__":
    main()

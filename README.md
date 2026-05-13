# cellcircuit

Python translation of the two Wolfram Mathematica notebooks in this repo:

- `Figures of Adler et al.nb` — dimensionless two-cell quasi-steady-state circuit.
- `Figures of Zhou et al Cell 2018.nb` — dimensional macrophage–fibroblast model.

Plus a three-cell **L-S-P** expansion framework (Labile / Stable / Permanent
cell archetypes) and combinatorial topology screening.

## Install

```bash
pip install -e .
```

Apple Silicon: scipy ≥ 1.11 and numpy ≥ 1.24 ship native arm64 wheels — no extra steps.

## Layout

```
src/cellcircuit/
  core/         ODE RHS functions, parameter dataclasses, QSS solver
  analysis/     fixed points, Jacobian, stability classification, screening
  viz/          phase portraits, faceted grids (decoupled from math)
  lsp/          three-cell L-S-P framework
  topologies/   combinatorial topology enumerator
examples/       reproductions of Adler 1E/1F/S1/2C/3B/4C/4E, Zhou 5B/5D/5F, plus L-S-P demo
tests/          unit tests
```

The math engine never imports from `viz/` or `lsp/` so the core is dashboard-safe.

## Run figure reproductions

```bash
python examples/adler_fig1e_phase.py
python examples/zhou_fig5b.py
python examples/lsp_demo.py
```

Output PNGs land in `examples/output/`.

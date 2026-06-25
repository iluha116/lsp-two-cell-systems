# cellcircuit

Python translation of the two Wolfram Mathematica notebooks in this repo:

- `Figures of Adler et al.nb` — dimensionless two-cell quasi-steady-state circuit.
- `Figures of Zhou et al Cell 2018.nb` — dimensional macrophage–fibroblast model.

Plus a three-cell **L-S-P** expansion framework (Labile / Stable / Permanent
cell archetypes) and combinatorial topology screening.
For Context here is a project Idea that I am working on:

This proposal aims to expand the mathematical model introduced in the paper, which describes how biological tissues maintain a stable size and cell proportion through feedback loops. In the original study, the focus was primarily on a simple system of two stable cells  (mature cells that divide when needed) and how they regulate each other to reach a steady state. We propose to build upon this foundation by making the model more representative of complex biological organs, incorporating three distinct types of cells: labile cells (L)(stem cells that divide and differentiate), stable cells (S), and permanent cells (P) (such as neurons, which do not divide but require growth factors to survive)



Our project will focus on modeling the six possible ways these three cell types can interact through secreted growth factors
(all the combinations of pairs - PP,PS,PL,SS,SL,LL).
While the original research mainly explored how stable cells regulate their own growth (SS),
our proposal investigates the remaining five types of interactions.
For example, we will model how permanent cells rely on survival factors from stable cells,
or how labile cells receive signals to either self-renew or differentiate.
By mathematically analyzing these six interaction combinations,
we hope to discover which specific feedback circuits for each of combinations  are necessary to keep complex tissues healthy.

The equations are:
## Cell Dynamics Equations
$$\frac{dX_{1}}{dt}=X_{1}\left(\lambda_{1}h(C_{21})\left(1-\frac{X_{1}}{K}\right)-\mu_{1}\right)$$
$$\frac{dX_{2}}{dt}=X_{2}(\lambda_{2}h(C_{12})-\mu_{2})$$
Growth Factor Dynamics Equations
$$\frac{dC_{12}}{dt}=\beta_{12}X_{1}-\alpha_{12}X_{2}h(C_{12})-\gamma C_{12}$$
$$\frac{dC_{21}}{dt}=\beta_{21}X_{2}\frac{k_{12}}{k_{12}+C_{12}}+\beta_{11}X_{1}-\alpha_{21}X_{1}h(C_{21})-\gamma C_{21}$$
Variable and Parameter Definitions:$X_{1}$: 
Concentration of cell type 1 (Fibroblasts, FB).
- $X_{2}$: Concentration of cell type 2 (Macrophages, MP).
- $C_{12}$: Concentration of growth factor CSF1 (secreted by $X_{1}$ to act on $X_{2}$).
- $C_{21}$: Concentration of growth factor PDGF (secreted by $X_{2}$ to act on $X_{1}$).
- $\lambda_{1}, \lambda_{2}$: Maximal proliferation rates of cell types $X_{1}$ and $X_{2}$ respectively.
- $\mu_{1}, \mu_{2}$: Removal/death rates of cell types $X_{1}$ and $X_{2}$ respectively.
- $K$: Carrying capacity at which the proliferation rate of $X_{1}$ drops to zero.
- $\beta_{12}$: Secretion rate of growth factor $C_{12}$ by $X_{1}$ cells.
- $\beta_{21}$: Secretion rate of growth factor $C_{21}$ by $X_{2}$ cells.
- $\beta_{11}$: Autocrine secretion rate of growth factor $C_{21}$ by $X_{1}$ cells.
- $\alpha_{12}$: Endocytosis rate of growth factor $C_{12}$ by $X_{2}$ cells.
- $\alpha_{21}$: Endocytosis rate of growth factor $C_{21}$ by $X_{1}$ cells.
- $\gamma$: Degradation/diffusion rate of the growth factors.
- $k_{12}$: Halfway binding affinity point for the cross-regulation/inhibitory effect of CSF1.
- $h(C_{ij})$: Michaelis-Menten-like function representing ligand-receptor binding affinity, defined textually as:
  $$h(C_{ij})=\frac{C_{ij}}{C_{ij}+k_{ij}}$$Where $k_{ij}$ is the halfway binding affinity effect point 
### Generalized Framework for All 144 Topologies of S-S
We do it to analytically screen all 144 potential structural topologies of two-cell interactions, the growth factor equations were generalized using interaction signs. The cell dynamics remain equivalent to the primary equations.
$$\frac{dC_{12}}{dt}=\beta_{12}X_{1}\left(1-\frac{1}{2}\theta(1+\theta)+\theta h(C_{21})\right)+\beta_{22}X_{2}-\alpha_{12}X_{2}h(C_{12})-\gamma C_{12}$$
$$\frac{dC_{21}}{dt}=\beta_{21}X_{2}\left(1-\frac{1}{2}\omega(1+\omega)+\omega h(C_{12})\right)+\beta_{11}X_{1}-\alpha_{21}X_{1}h(C_{21})-\gamma C_{21}$$
## Labile-labile:
$$\frac{dS}{dt}=0$$
$$\frac{dX_{1}}{dt}=S\cdot\lambda_{1}\cdot h(C_{21})-X_1\cdot\mu_{1}$$
$$\frac{dX_{2}}{dt}=S\cdot\lambda_{2}\cdot h(C_{12})-X_2\cdot\mu_{2}$$

In our system S is a constant number of cells. And the cytokines are: 
$$\frac{dC_{12}}{dt}=\beta_{12}X_{1}\left(1-\frac{1}{2}\theta(1+\theta)+\theta h(C_{21})\right)-h(C_{12})\cdot(\alpha_{12}\cdot S+\alpha'{12}\cdot X{2})-\gamma C_{12}$$
$$\frac{dC_{21}}{dt}=\beta_{21}X_{2}\left(1-\frac{1}{2}\omega(1+\omega)+\omega h(C_{12})\right)-h(C_{21})\cdot(\alpha_{21}\cdot S+\alpha'{21}\cdot X{1})-\gamma C_{21}$$
## Extended Labile-Labile including autoregulation and inhibition by target cytokines:
1. $F_\epsilon(C) = 1 - \frac{1}{2}\epsilon(1+\epsilon) + \epsilon \cdot h(C)$.
$$\frac{dX_{1}}{dt}=S\cdot\lambda_{1}\cdot F_{\epsilon_1}(C_{21})-X_1\cdot\mu_{1}$$
$$\frac{dX_{2}}{dt}=S\cdot\lambda_{2}\cdot F_{\epsilon_2}(C_{12})-X_2\cdot\mu_{2}$$If $\epsilon = 1$: $F_1(C) = \frac{C}{1+C}$. The cytokine induces differentiation (Requires signal to grow).If $\epsilon = -1$: $F_{-1}(C) = 1 - \frac{C}{1+C} = \frac{1}{1+C}$. The cytokine represses differentiation (Constitutive growth that shrinks when the signal arrives).
2. Cytokine Dynamics (Autocrine Expansion):
We  add the $\beta_{11}X_1$ and $\beta_{22}X_2$ terms as linear autocrine secretion, exactly as they appear in the S-S equations:
$$\frac{dC_{12}}{dt}=\beta_{12}X_{1}F_\theta(C_{21}) + \mathbf{\beta_{22}X_2} -h(C_{12})\cdot(\alpha_{12} S+\alpha'_{12} X_{2})-\gamma C_{12}$$
$$\frac{dC_{21}}{dt}=\beta_{21}X_{2}F_\omega(C_{12}) + \mathbf{\beta_{11}X_1} -h(C_{21})\cdot(\alpha_{21} S+\alpha'_{21} X_{1})-\gamma C_{21}$$

Let's define our dimensionless variables (denoted by the tilde):
- Time: $\tilde{t} = \mu_1 t$
- Cells: $\tilde{X}_1 = \frac{X_1}{S}$ and $\tilde{X}_2 = \frac{X_2}{S}$
- Cytokines: $\tilde{C}_{12} = \frac{C_{12}}{k_{12}}$ and $\tilde{C}_{21} = \frac{C_{21}}{k_{21}}$

If we substitute these into the cell equations, the $S$ cancels out beautifully:
$$\frac{d\tilde{X}_1}{d\tilde{t}} = \tilde{\lambda}_1 \frac{\tilde{C}_{21}}{1+\tilde{C}_{21}} - \tilde{X}_1$$
$$\frac{d\tilde{X}_2}{d\tilde{t}} = \tilde{\mu} \left( \tilde{\lambda}_2 \frac{\tilde{C}_{12}}{1+\tilde{C}_{12}} - \tilde{X}_2 \right)$$
Where: $\tilde{\lambda}_1 = \frac{\lambda_{21}}{\mu_1}$, $\tilde{\lambda}_2 = \frac{\lambda_{12}}{\mu_2}$, and $\tilde{\mu} = \frac{\mu_2}{\mu_1}$.
Now, substitute the scaling into the Cytokine equations and divide out $\gamma k_{ij}$ just like before. 

Setting them to Quasi-Steady-State ($0$), we get:$$0 = \tilde{\beta}_{12}\tilde{X}_1\left(1-\frac{1}{2}\theta(1+\theta)+\theta \frac{\tilde{C}_{21}}{1+\tilde{C}_{21}}\right) - \left( \tilde{\alpha}_{12} + \tilde{\alpha}'_{12}\tilde{X}_2 \right) \frac{\tilde{C}_{12}}{1+\tilde{C}_{12}} - \tilde{C}_{12}$$$$0 = \tilde{\beta}_{21}\tilde{X}_2\left(1-\frac{1}{2}\omega(1+\omega)+\omega \frac{\tilde{C}_{12}}{1+\tilde{C}_{12}}\right) - \left( \tilde{\alpha}_{21} + \tilde{\alpha}'_{21}\tilde{X}_1 \right) \frac{\tilde{C}_{21}}{1+\tilde{C}_{21}} - \tilde{C}_{21}$$Notice what happened to the dimensionless parameters:
- Secretion: $\tilde{\beta}_{12} = \frac{\beta_{12} S}{\gamma k_{12}}$ and $\tilde{\beta}_{21} = \frac{\beta_{21} S}{\gamma k_{21}}$ (Because we scaled $X_2$ by $S$ instead of $\beta_{21}$, $\tilde{\beta}_{21}$ survives and remains symmetric!)Stem Cell Sink: $\tilde{\alpha}_{12} = \frac{\alpha_{12} S}{\gamma k_{12}}$Differentiated Sink: $\tilde{\alpha}'_{12} = \frac{\alpha'_{12} S}{\gamma k_{12}}$
## Permanent - Permanent
$$\frac{dX_1}{dt} = - \delta_1 \cdot \left( \frac{K_1}{K_1 + C_{21}} \right) \cdot X_1$$
$$\frac{dX_2}{dt} = - \delta_2 \cdot \left( \frac{K_2}{K_2 + C_{12}} \right) \cdot X_2$$
The cytokine equations are identical to the Stable-Stable circuit- 
$$\frac{dC_{12}}{dt} = \beta_{12}X_1 \cdot F_\theta(C_{21}) + \beta_{22}X_2 - \alpha_{12}X_2 \cdot h(C_{12}) - \gamma C_{12}$$
$$\frac{dC_{21}}{dt} = \beta_{21}X_2 \cdot F_\omega(C_{12}) + \beta_{11}X_1 - \alpha_{21}X_1 \cdot h(C_{21}) - \gamma C_{21}$$(Where $h(C) = \frac{C}{1+C}$ and $F_\theta(C) = 1 - \frac{1}{2}\theta(1+\theta) + \theta h(C)$)

## Install

```bash
pip install -e .v                                                                          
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

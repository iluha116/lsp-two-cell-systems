"""Phase-portrait drawing primitives.

Three composable helpers:

- :func:`phase_portrait` draws a streamplot of the 2-D vector field on an
  existing ``Axes``. Pass it any callable ``(x1, x2) → (dx1, dx2)`` that
  takes scalar inputs (which all of our cores already provide).

- :func:`overlay_trajectory` adds a single trajectory line.

- :func:`mark_fixed_points` overlays markers for fixed points, styled by
  their stability label.

The math core can return its vector field, fixed points, and stability
classification independently — these helpers just consume those outputs.
"""

from __future__ import annotations

from typing import Callable, Iterable, Sequence

import numpy as np
from numpy.typing import NDArray

from core import integrate_field_qss


# Lazy import: matplotlib is only required when these helpers actually run.
def _mpl():
    import matplotlib.pyplot as plt
    return plt


def _build_field_grid(
    field_fn: Callable,
    x1_range: tuple[float, float],
    x2_range: tuple[float, float],
    n: int,
) -> tuple[NDArray, NDArray, NDArray, NDArray]:
    x1 = np.linspace(x1_range[0], x1_range[1], n)
    x2 = np.linspace(x2_range[0], x2_range[1], n)
    X1, X2 = np.meshgrid(x1, x2)
    U = np.zeros_like(X1)
    V = np.zeros_like(X1)
    for i in range(X1.shape[0]):
        for j in range(X1.shape[1]):
            d = field_fn(float(X1[i, j]), float(X2[i, j]))
            U[i, j] = d[0]
            V[i, j] = d[1]
    return X1, X2, U, V


def phase_portrait(
    field_fn: Callable,
    *,
    ax=None,
    x1_range: tuple[float, float] = (-0.02, 1.0),
    x2_range: tuple[float, float] = (-0.02, 3.0),
    n: int = 35,
    density: float = 1.4,
    color: str = "0.25",
    linewidth: float = 0.7,
    arrowsize: float = 0.9,
    title: str | None = None,
):
    """Draw a streamplot of a 2-D vector field.

    ``field_fn(x1, x2) → (dx1, dx2)`` must accept scalar floats. For our
    cores, wrap as e.g. ``lambda a, b: adler_field(0, (a, b), params)``.

    Returns the ``Axes`` for chaining.
    """
    plt = _mpl()
    if ax is None:
        _fig, ax = plt.subplots(figsize=(4.5, 4.5))
    X1, X2, U, V = _build_field_grid(field_fn, x1_range, x2_range, n)
    speed = np.sqrt(U * U + V * V)
    lw = linewidth * (1.0 + 0.6 * speed / (speed.max() + 1e-12))
    ax.streamplot(X1, X2, U, V, color=color, density=density,
                  linewidth=lw, arrowsize=arrowsize)
    ax.set_xlim(x1_range)
    ax.set_ylim(x2_range)
    ax.set_xlabel("x1")
    ax.set_ylabel("x2")
    if title:
        ax.set_title(title, size=10)
    return ax


def overlay_trajectory(
    ax,
    t: NDArray,
    x1: NDArray,
    x2: NDArray,
    *,
    color: str = "tab:blue",
    linewidth: float = 1.8,
    marker_start: bool = True,
    label: str | None = None,
):
    """Overlay a single time-parameterised trajectory on a phase plot."""
    ax.plot(x1, x2, color=color, linewidth=linewidth, label=label)
    if marker_start:
        ax.plot([x1[0]], [x2[0]], "o", color=color, markersize=4)
    return ax


# Marker style per stability label — keep the math layer free of color choices.
_FP_STYLE = {
    "stable_node": dict(marker="o", facecolor="black", edgecolor="black", s=55),
    "stable_spiral": dict(marker="o", facecolor="black", edgecolor="black", s=55),
    "saddle": dict(marker="x", facecolor="firebrick", edgecolor="firebrick", s=70),
    "unstable_node": dict(marker="o", facecolor="white", edgecolor="black", s=55),
    "unstable_spiral": dict(marker="o", facecolor="white", edgecolor="black", s=55),
    "center": dict(marker="o", facecolor="lightgray", edgecolor="black", s=55),
    "degenerate": dict(marker="s", facecolor="gray", edgecolor="black", s=55),
}


def mark_fixed_points(ax, reports: Iterable) -> None:
    """Overlay markers for fixed points styled by their stability label.

    ``reports`` is the per-point list returned by
    :func:`cellcircuit.analysis.classify`. Each ``StabilityReport`` exposes
    ``.point`` (2-vector) and ``.label`` (StabilityLabel enum or string).
    """
    for r in reports:
        p = np.asarray(r.point, dtype=float)
        if p.size < 2:
            continue
        key = getattr(r.label, "value", str(r.label))
        style = _FP_STYLE.get(key, _FP_STYLE["degenerate"])
        ax.scatter([p[0]], [p[1]], zorder=10, **style)


def plot_phase_diagram(circuit, title="", x1_range = (-0.02, 1.0), x2_range=(-0.05, 3.0)):

    # 2. Wrap the class RHS method for the streamplot
    def field_fn(x1, x2):
        return circuit.rhs(0.0, (x1, x2))

    ax = phase_portrait(
        field_fn,
        x1_range=x1_range,
        x2_range=x2_range,
        n=35,
        title=title,
    )

    initial_conditions = [
        ((0.3, 0.5), "tab:blue"),
        ((0.05, 0.5), "tab:red"),
        ((0.2, 0), "darkgreen"),
    ]

    for ic, color in initial_conditions:
        # Wrap circuit.rhs so the integrator can swallow the kwargs safely
        t, x1, x2 = integrate_field_qss(
            lambda t_, y_, _params=None: circuit.rhs(t_, y_),
            ic,
            t_span=(0, 30),
            n_points=400
        )
        overlay_trajectory(ax, t, x1, x2, color=color)
    return ax




def plot_nullclines(
    ax,
    circuit,
    *,
    x1_range=(0, 1),
    x2_range=(0, 3),
    n=300,
):
    x1 = np.linspace(*x1_range, n)
    x2 = np.linspace(*x2_range, n)

    X1, X2 = np.meshgrid(x1, x2)

    DX1 = np.zeros_like(X1)
    DX2 = np.zeros_like(X2)

    for i in range(n):
        for j in range(n):
            dx = circuit.rhs(0.0, (X1[i, j], X2[i, j]))
            DX1[i, j] = dx[0]
            DX2[i, j] = dx[1]

    # dX1/dt = 0
    ax.contour(
        X1, X2, DX1,
        levels=[0],
        colors="red",
        linewidths=2,
    )

    # dX2/dt = 0
    ax.contour(
        X1, X2, DX2,
        levels=[0],
        colors="blue",
        linewidths=2,
    )

    return ax
































































































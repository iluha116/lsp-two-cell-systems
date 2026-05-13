"""Faceted-grid layout with INDEPENDENT axes per facet.

Used for the LSP six-pair comparison, the Adler Fig 2C NoCC-vs-CC comparison,
and any time you want side-by-side phase portraits whose axis ranges differ.

Unlike the default ``plt.subplots(sharex=True, sharey=True)``, this helper
deliberately *does not* share axes — each panel gets its own x/y limits and
ticks. That matches your stated requirement: "arrange the phase portraits in
a faceted grid with custom, independent axes for each chart rather than
layering them on top of one another".
"""

from __future__ import annotations

import math
from typing import Callable, Iterable, Sequence


def faceted_grid(
    panels: Sequence[tuple[str, Callable]],
    *,
    n_cols: int | None = None,
    panel_size: tuple[float, float] = (3.6, 3.6),
    suptitle: str | None = None,
    tight: bool = True,
):
    """Lay out one panel per ``(title, draw_fn)`` pair on independent axes.

    ``draw_fn(ax)`` is called with the freshly-created axes; the caller is
    responsible for everything that goes on each panel (streamplot,
    trajectories, fixed-point markers, axis labels, etc.). This keeps the
    facet helper agnostic to the kind of plot in each cell.

    Returns the ``Figure``.
    """
    import matplotlib.pyplot as plt

    n = len(panels)
    if n == 0:
        raise ValueError("faceted_grid requires at least one panel.")
    if n_cols is None:
        n_cols = min(3, n) if n <= 6 else math.ceil(math.sqrt(n))
    n_rows = math.ceil(n / n_cols)

    fig_w = n_cols * panel_size[0]
    fig_h = n_rows * panel_size[1] + (0.4 if suptitle else 0.0)
    fig, axes = plt.subplots(
        n_rows, n_cols,
        figsize=(fig_w, fig_h),
        squeeze=False,
    )

    flat_axes = axes.ravel()
    for k, (title, draw_fn) in enumerate(panels):
        ax = flat_axes[k]
        draw_fn(ax)
        if title:
            ax.set_title(title)

    # Hide any unused axes.
    for k in range(n, flat_axes.size):
        flat_axes[k].set_visible(False)

    if suptitle:
        fig.suptitle(suptitle, y=0.995)
    if tight:
        fig.tight_layout()
    return fig

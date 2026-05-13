"""Thin convenience wrappers around :func:`scipy.integrate.solve_ivp`.

These exist so example scripts don't have to remember the same boilerplate
(method choice, dense output, default rtol/atol). They return the raw
``solve_ivp`` result so callers retain full control.
"""

from __future__ import annotations

from typing import Callable, Sequence

import numpy as np
from numpy.typing import NDArray
from scipy.integrate import solve_ivp


def integrate_rhs(
    rhs: Callable,
    y0: Sequence[float],
    t_span: tuple[float, float] = (0.0, 100.0),
    *,
    params=None,
    method: str = "LSODA",
    t_eval: NDArray[np.float64] | None = None,
    rtol: float = 1e-8,
    atol: float = 1e-10,
    dense_output: bool = True,
):
    """Integrate ``rhs(t, y, params) → dy/dt`` with sensible defaults.

    ``method='LSODA'`` is robust for the stiff Adler DAE relaxation; switch
    to ``'RK45'`` for the pure QSS field if you want speed.
    """
    args = (params,) if params is not None else ()
    return solve_ivp(
        rhs,
        t_span,
        np.asarray(y0, dtype=float),
        method=method,
        t_eval=t_eval,
        args=args,
        rtol=rtol,
        atol=atol,
        dense_output=dense_output,
    )


def integrate_field_qss(
    field: Callable,
    y0: Sequence[float],
    t_span: tuple[float, float] = (0.0, 30.0),
    *,
    params=None,
    n_points: int = 400,
):
    """Convenience for phase-portrait overlays: integrate the 2-D field on a
    uniform ``t_eval`` grid and return ``(t, x1, x2)``.
    """
    t_eval = np.linspace(t_span[0], t_span[1], n_points)
    sol = integrate_rhs(field, y0, t_span, params=params, method="LSODA",
                        t_eval=t_eval, dense_output=False)
    return sol.t, sol.y[0], sol.y[1]

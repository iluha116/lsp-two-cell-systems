"""Jacobian computation, eigenvalue analysis, and ON/OFF/ON-OFF classifier.

The 'ON / OFF / ON-OFF' nomenclature comes from the Adler paper:

- **OFF**:    a stable fixed point at the origin (both cell populations zero).
- **ON**:     a stable fixed point with both populations strictly positive.
- **ON-OFF**: bistability — both an OFF and an ON stable fixed point coexist,
              separated by an unstable saddle (the *Allee threshold*).
- **MONO**:   only one stable fixed point exists; either fully ON or fully OFF.

Each candidate fixed point gets:

- a stability label (stable / unstable / saddle / center) from the sign of
  the real parts of the Jacobian eigenvalues;
- a coordinate label (origin / on-axis / interior) from its location.

The regime classifier then aggregates labels across all fixed points.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from typing import Callable, Sequence

import numpy as np
from numpy.typing import NDArray
from sympy.testing.pytest import ON_CI

from .fixed_points import FixedPoint


class StabilityLabel(str, Enum):
    STABLE_NODE = "stable_node"
    STABLE_SPIRAL = "stable_spiral"
    UNSTABLE_NODE = "unstable_node"
    UNSTABLE_SPIRAL = "unstable_spiral"
    SADDLE = "saddle"
    CENTER = "center"
    DEGENERATE = "degenerate"


@dataclass
class StabilityReport:
    point: NDArray[np.float64]
    eigenvalues: NDArray[np.complex128]
    label: StabilityLabel
    location: str   # "origin" | "axis" | "interior"

def serialize_report(report: StabilityReport) -> dict:
    """Converts a StabilityReport into a 100% JSON-safe dictionary."""
    return {
        "point": report.point.tolist(),
        "eigenvalues": {
            "real": report.eigenvalues.real.tolist(),
            "imag": report.eigenvalues.imag.tolist()
        },
        "label": report.label.value, # Extracts the string from the Enum
        "location": report.location
    }

def deserialize_report(data: dict) -> StabilityReport:
    """Reconstructs a StabilityReport from a parsed JSON dictionary."""
    # Recombine the real and imaginary parts into a complex128 array
    real_part = np.array(data["eigenvalues"]["real"], dtype=np.float64)
    imag_part = np.array(data["eigenvalues"]["imag"], dtype=np.float64)
    complex_eigs = real_part + 1j * imag_part

    return StabilityReport(
        point=np.array(data["point"], dtype=np.float64),
        eigenvalues=complex_eigs,
        label=StabilityLabel(data["label"]), # Rebuilds the Enum
        location=data["location"]
    )




def jacobian(
    rhs: Callable,
    y: Sequence[float],
    *,
    params=None,
    eps: float = 1e-6,
) -> NDArray[np.float64]:
    """Central-difference Jacobian of ``rhs(0, y, params)`` at ``y``.

    Adequate for the smooth fields used here. Roughly machine-eps² accuracy
    at the chosen ``eps``; tighten only if you see noisy eigenvalues.
    """
    y_arr = np.asarray(y, dtype=float)
    n = y_arr.size
    args = (params,) if params is not None else ()
    J = np.empty((n, n), dtype=float)
    for j in range(n):
        h = eps * (1.0 + abs(y_arr[j]))
        yp = y_arr.copy(); yp[j] += h
        ym = y_arr.copy(); ym[j] -= h
        J[:, j] = (np.asarray(rhs(0.0, yp, *args)) - np.asarray(rhs(0.0, ym, *args))) / (2.0 * h)
    return J


def _label_eigs(eigs: NDArray[np.complex128]) -> StabilityLabel:
    real = np.real(eigs)
    imag = np.imag(eigs)
    pos = np.sum(real > 1e-9)
    neg = np.sum(real < -1e-9)
    zero = eigs.size - pos - neg
    has_imag = bool(np.any(np.abs(imag) > 1e-9))

    if zero == eigs.size:
        return StabilityLabel.DEGENERATE
    if pos == 0 and neg > 0 and zero == 0:
        return StabilityLabel.STABLE_SPIRAL if has_imag else StabilityLabel.STABLE_NODE
    if neg == 0 and pos > 0 and zero == 0:
        return StabilityLabel.UNSTABLE_SPIRAL if has_imag else StabilityLabel.UNSTABLE_NODE
    if pos > 0 and neg > 0:
        return StabilityLabel.SADDLE
    if pos == 0 and neg == 0:
        return StabilityLabel.CENTER
    return StabilityLabel.DEGENERATE


def _locate(y: NDArray[np.float64], origin_tol: float = 1e-6) -> str:
    if np.all(np.abs(y) < origin_tol):
        return "origin"
    if np.any(np.abs(y) < origin_tol):
        return "axis"
    return "interior"



from typing import Literal

# Define the custom type
RegimeType = Literal["ON-AND-ON-OFF", "ON", "ON-OFF", "UNSTABLE", "ERROR"]
ON_AND_ON_OFF:RegimeType = "ON-AND-ON-OFF"
ON:RegimeType = "ON"
ON_OFF:RegimeType = "ON-OFF"
UNSTABLE:RegimeType = "UNSTABLE"
ERROR:RegimeType = "ERROR"
def classify(
    rhs: Callable,
    fixed_points: Sequence[FixedPoint],
    *,
    params=None,
) -> tuple[list[StabilityReport], RegimeType]:
    """Return per-point stability reports and an overall regime label.

    Regime labels:
        ``"ON"``         — only an interior point is stable.
        ``"ON-OFF"``     — origin stable AND an interior point stable.
        ``"UNSTABLE"``   — no stable fixed points found (limit cycle / blowup).
        ``"AXIS-ONLY"``  — only axis-bound stable points (one cell extinct).
    """
    reports: list[StabilityReport] = []
    for fp in fixed_points:
        J = jacobian(rhs, fp.state, params=params)
        eigs = np.linalg.eigvals(J)
        label = _label_eigs(eigs)
        loc = _locate(fp.state)
        reports.append(StabilityReport(point=fp.state, eigenvalues=eigs,
                                       label=label, location=loc))

    stable = [
        r for r in reports
        if r.label in (StabilityLabel.STABLE_NODE, StabilityLabel.STABLE_SPIRAL)
           or (r.label == StabilityLabel.SADDLE and r.location == "axis")
    ]
    has_off = any(r.location == "origin" for r in stable)
    has_on = any(r.location == "interior" for r in stable)
    has_axis = any(r.location == "axis" for r in stable)
    assert has_off == True
    if has_axis and has_on:
        regime = ON_AND_ON_OFF
    elif has_on:
        regime = ON
    elif has_axis:
        regime = ON_OFF
    else:
        regime = UNSTABLE

    return reports, regime

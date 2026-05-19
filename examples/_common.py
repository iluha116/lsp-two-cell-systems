"""Shared helpers for example scripts (output directory, matplotlib defaults)."""

from __future__ import annotations

import os
from datetime import date
from pathlib import Path

# OUTPUT_DIR = Path(__file__).resolve().parent / "output"
OUTPUT_DIR = Path(__file__).resolve().parent / f"plots/{date.today()}"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


def save(fig, name: str) -> Path:
    """Save ``fig`` as ``examples/output/{name}.png`` and return the path."""
    path = OUTPUT_DIR / f"{name}.png"
    fig.savefig(path, dpi=130, bbox_inches="tight")
    return path
def get_plot_folder():
    return OUTPUT_DIR

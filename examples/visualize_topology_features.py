"""
Visualization of topology feature patterns.

This script reads the topology-screen JSON output and creates plots that help
visualize which edge types and topology features are associated with stability.
"""

import json
from pathlib import Path

import matplotlib.pyplot as plt


PROJECT_ROOT = Path(__file__).resolve().parents[1]
RESULTS_PATH = (
    PROJECT_ROOT
    / "examples"
    / "plots"
    / "2026-06-15"
    / "topology_screen_results_n_100_SS_cc1_1.0_cc2_inf_base.json"
)

OUTPUT_DIR = PROJECT_ROOT / "examples" / "plots" / "feature_analysis"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

STABLE_COLORS = {"green", "blue"}


def classify_topology(result):
    if result["on_and_on_off_hits"] > 0:
        return "green"
    if result["on_hits"] > 0:
        return "blue"
    return "white"


def build_rows(results):
    rows = []

    for result in results:
        descriptor = result["spec"]["descriptor"]

        row = {
            "name": result["spec"]["name"],
            "omega": descriptor["omega"],
            "theta": descriptor["theta"],
            "alpha12": descriptor["a12"],
            "alpha21": descriptor["a21"],
            "beta11": descriptor["b11"],
            "beta22": descriptor["b22"],
            "color": classify_topology(result),
        }

        row["stable"] = row["color"] in STABLE_COLORS
        row["has_autocrine"] = row["beta11"] == 1 or row["beta22"] == 1
        row["has_internalization"] = row["alpha12"] == 1 or row["alpha21"] == 1
        row["has_negative_cross"] = row["omega"] == -1 or row["theta"] == -1
        row["has_positive_cross"] = row["omega"] == 1 or row["theta"] == 1

        rows.append(row)

    return rows


def plot_stable_fraction_by_feature(rows):
    features_to_plot = {
        "beta11=1": lambda row: row["beta11"] == 1,
        "beta22=1": lambda row: row["beta22"] == 1,
        "alpha12=1": lambda row: row["alpha12"] == 1,
        "alpha21=1": lambda row: row["alpha21"] == 1,
        "autocrine": lambda row: row["has_autocrine"],
        "internalization": lambda row: row["has_internalization"],
        "negative cross": lambda row: row["has_negative_cross"],
        "positive cross": lambda row: row["has_positive_cross"],
    }

    labels = []
    fractions = []

    for label, condition in features_to_plot.items():
        matching = [row for row in rows if condition(row)]
        stable_count = sum(row["stable"] for row in matching)
        fraction = stable_count / len(matching) if matching else 0

        labels.append(label)
        fractions.append(fraction)

    plt.figure(figsize=(10, 5))
    plt.bar(labels, fractions)
    plt.ylabel("Stable fraction")
    plt.ylim(0, 1)
    plt.title("Stable fraction by topology feature")
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()

    output_path = OUTPUT_DIR / "stable_fraction_by_feature.png"
    plt.savefig(output_path, dpi=300)
    plt.close()

    print(f"Saved: {output_path}")


def plot_feature_enrichment_by_color(rows):
    color_groups = {
        "green": [row for row in rows if row["color"] == "green"],
        "blue": [row for row in rows if row["color"] == "blue"],
        "white": [row for row in rows if row["color"] == "white"],
    }

    features_to_plot = {
        "beta11=1": lambda row: row["beta11"] == 1,
        "beta22=1": lambda row: row["beta22"] == 1,
        "alpha12=1": lambda row: row["alpha12"] == 1,
        "alpha21=1": lambda row: row["alpha21"] == 1,
        "negative cross": lambda row: row["has_negative_cross"],
        "positive cross": lambda row: row["has_positive_cross"],
    }

    labels = list(features_to_plot.keys())

    for color, group in color_groups.items():
        fractions = []

        for condition in features_to_plot.values():
            count = sum(condition(row) for row in group)
            fraction = count / len(group) if group else 0
            fractions.append(fraction)

        plt.figure(figsize=(10, 5))
        plt.bar(labels, fractions)
        plt.ylabel("Fraction within color group")
        plt.ylim(0, 1)
        plt.title(f"Feature enrichment in {color} topologies")
        plt.xticks(rotation=45, ha="right")
        plt.tight_layout()

        output_path = OUTPUT_DIR / f"feature_enrichment_{color}.png"
        plt.savefig(output_path, dpi=300)
        plt.close()

        print(f"Saved: {output_path}")


def main():
    with open(RESULTS_PATH, "r", encoding="utf-8") as file:
        results = json.load(file)

    rows = build_rows(results)

    plot_stable_fraction_by_feature(rows)
    plot_feature_enrichment_by_color(rows)


if __name__ == "__main__":
    main()
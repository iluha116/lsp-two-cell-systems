"""
Presentation-ready plots for SS topology stability analysis.

Important:
This script is adapted to the 2026-06-15 SS results file.

Current classification:
- green = topology has at least one ON_AND_ON_OFF hit
- blue  = topology has at least one ON hit, but no ON_AND_ON_OFF hit
- white = neither green nor blue

Stable topologies are defined as green or blue.
"""

import json
from pathlib import Path

import matplotlib.pyplot as plt


PROJECT_ROOT = Path(__file__).resolve().parents[1]

RESULTS_PATH = (
    PROJECT_ROOT
    / "examples"
    / "plots"
    / "2026-06-21"
    / "topology_screen_results_n_200_SS_cc1_1_cc2_inf_base.json"
)

OUTPUT_DIR = PROJECT_ROOT / "examples" / "plots" / "presentation_feature_plots"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

STABLE_COLORS = {"green", "blue"}


def classify_topology(result):
    """
    Match the classification used in analyze_topology_features.py.
    """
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

        row["has_negative_cross"] = row["omega"] == -1 or row["theta"] == -1
        row["has_positive_cross"] = row["omega"] == 1 or row["theta"] == 1
        row["both_cross_negative"] = row["omega"] == -1 and row["theta"] == -1
        row["both_cross_positive"] = row["omega"] == 1 and row["theta"] == 1

        row["has_internalization"] = row["alpha12"] == 1 or row["alpha21"] == 1
        row["has_both_internalization"] = (
            row["alpha12"] == 1 and row["alpha21"] == 1
        )

        return_row = row
        rows.append(return_row)

    return rows


def stable_fraction(rows, condition):
    matching = [row for row in rows if condition(row)]

    if not matching:
        return 0, 0, 0

    stable_count = sum(row["stable"] for row in matching)
    total = len(matching)
    fraction = stable_count / total

    return fraction, stable_count, total


def fraction_with_feature(rows, condition):
    if not rows:
        return 0, 0, 0

    count = sum(condition(row) for row in rows)
    total = len(rows)
    fraction = count / total

    return fraction, count, total

import numpy as np
def save_bar_plot(
    labels,
    values,
    title,
    ylabel,
    output_name,
    annotations=None,
    theoretical_values=None,
):
    plt.figure(figsize=(8, 5))

    x = np.arange(len(labels))
    width = 0.4

    bars = plt.bar(x - width/2, values, width, label="Observed")

    if theoretical_values is not None:
        theoretical_bars = plt.bar(
            x + width/2,
            theoretical_values,
            width,
            label="Theory",
        )
        for index, bar in enumerate(theoretical_bars):
            height = bar.get_height()

            text = f"{height:.2f}"
            text += f"\n{theoretical_values[index]}"

            plt.text(
                bar.get_x() + bar.get_width()/2,
                min(height, 1),
                text,
                ha="center",
                va="bottom",
                fontsize=10,
            )
        plt.legend()

    plt.ylim(0, 1.08)
    plt.ylabel(ylabel, fontsize=18)
    plt.title(title, fontsize=20, pad=10)

    plt.xticks(x, labels, rotation=20, ha="right", fontsize=18)
    plt.tick_params(axis="x", pad=10)

    for index, bar in enumerate(bars):
        height = bar.get_height()

        text = f"{height:.2f}"
        if annotations is not None:
            text += f"\n{annotations[index]}"

        plt.text(
            bar.get_x() + bar.get_width()/2,
            min(height, 1),
            text,
            ha="center",
            va="bottom",
            fontsize=10,
        )

    plt.tight_layout()
    plt.savefig(output_name, dpi=300)
    plt.close()


def plot_alpha12_effect(rows):
    labels = ["alpha12=0", "alpha12=1"]
    conditions = [
        lambda row: row["alpha12"] == 0,
        lambda row: row["alpha12"] == 1,
    ]

    values = []
    annotations = []

    for condition in conditions:
        fraction, stable_count, total = stable_fraction(rows, condition)
        values.append(fraction)
        annotations.append(f"{stable_count}/{total}")

    save_bar_plot(
        labels,
        values,
        "Effect of alpha12 internalization on stability",
        "Stable fraction",
        "01_alpha12_internalization_effect.png",
        annotations,
    )


def plot_theta_effect(rows):
    labels = ["theta=-1", "theta=0", "theta=+1"]
    conditions = [
        lambda row: row["theta"] == -1,
        lambda row: row["theta"] == 0,
        lambda row: row["theta"] == 1,
    ]

    values = []
    annotations = []

    for condition in conditions:
        fraction, stable_count, total = stable_fraction(rows, condition)
        values.append(fraction)
        annotations.append(f"{stable_count}/{total}")

    save_bar_plot(
        labels,
        values,
        "Effect of theta cross-regulation on stability",
        "Stable fraction",
        "02_theta_cross_regulation_effect.png",
        annotations,
    )


def plot_omega_effect(rows):
    labels = ["omega=-1", "omega=0", "omega=+1"]
    conditions = [
        lambda row: row["omega"] == -1,
        lambda row: row["omega"] == 0,
        lambda row: row["omega"] == 1,
    ]

    values = []
    annotations = []

    for condition in conditions:
        fraction, stable_count, total = stable_fraction(rows, condition)
        values.append(fraction)
        annotations.append(f"{stable_count}/{total}")

    save_bar_plot(
        labels,
        values,
        "Effect of omega cross-regulation on stability",
        "Stable fraction",
        "03_omega_cross_regulation_effect.png",
        annotations,
    )


def plot_negative_vs_positive_cross(rows):
    labels = ["negative cross", "positive cross"]
    conditions = [
        lambda row: row["has_negative_cross"],
        lambda row: row["has_positive_cross"],
    ]

    values = []
    annotations = []

    for condition in conditions:
        fraction, stable_count, total = stable_fraction(rows, condition)
        values.append(fraction)
        annotations.append(f"{stable_count}/{total}")

    save_bar_plot(
        labels,
        values,
        "Negative vs positive cross-regulation",
        "Stable fraction",
        "04_negative_vs_positive_cross.png",
        annotations,
    )


def plot_both_negative_vs_both_positive(rows):
    labels = ["both negative", "both positive"]
    conditions = [
        lambda row: row["both_cross_negative"],
        lambda row: row["both_cross_positive"],
    ]

    values = []
    annotations = []

    for condition in conditions:
        fraction, stable_count, total = stable_fraction(rows, condition)
        values.append(fraction)
        annotations.append(f"{stable_count}/{total}")

    save_bar_plot(
        labels,
        values,
        "Both negative vs both positive cross-regulation",
        "Stable fraction",
        "05_both_negative_vs_both_positive_cross.png",
        annotations,
    )


def plot_green_blue_beta11(rows):
    green_rows = [row for row in rows if row["color"] == "green"]
    blue_rows = [row for row in rows if row["color"] == "blue"]
    white_rows = [row for row in rows if row["color"] == "white"]

    labels = ["green", "blue", "white"]
    groups = [green_rows, blue_rows, white_rows]

    values = []
    annotations = []

    for group in groups:
        fraction, count, total = fraction_with_feature(
            group, lambda row: row["beta11"] == 1
        )
        values.append(fraction)
        annotations.append(f"{count}/{total}")

    save_bar_plot(
        labels,
        values,
        "beta11 distribution across topology classes",
        "Fraction with beta11=1",
        "06_beta11_by_color_class.png",
        annotations,
    )


def plot_alpha12_beta22_interaction(rows):
    labels = [
        "alpha12=0\nbeta22=1",
        "alpha12=1\nbeta22=1",
        "alpha12=1\nbeta22=0",
    ]

    conditions = [
        lambda row: row["alpha12"] == 0 and row["beta22"] == 1,
        lambda row: row["alpha12"] == 1 and row["beta22"] == 1,
        lambda row: row["alpha12"] == 1 and row["beta22"] == 0,
    ]

    values = []
    annotations = []

    for condition in conditions:
        fraction, stable_count, total = stable_fraction(rows, condition)
        values.append(fraction)
        annotations.append(f"{stable_count}/{total}")

    save_bar_plot(
        labels,
        values,
        "alpha12 supports stability when beta22 is present",
        "Stable fraction",
        "07_alpha12_beta22_interaction.png",
        annotations,
        theoretical_values=[0, 0, 0.5],
    )


def plot_both_internalization_effect(rows):
    labels = ["not both\ninternalization", "both\ninternalization"]
    conditions = [
        lambda row: not row["has_both_internalization"],
        lambda row: row["has_both_internalization"],
    ]

    values = []
    annotations = []

    for condition in conditions:
        fraction, stable_count, total = stable_fraction(rows, condition)
        values.append(fraction)
        annotations.append(f"{stable_count}/{total}")

    save_bar_plot(
        labels,
        values,
        "Effect of two-sided internalization on stability",
        "Stable fraction",
        "08_both_internalization_effect.png",
        annotations,
    )


def print_validation_summary(rows):
    print("\nValidation summary")
    print("------------------")

    color_counts = {}
    for row in rows:
        color_counts[row["color"]] = color_counts.get(row["color"], 0) + 1

    print("Color counts:", color_counts)

    for label, condition in {
        "alpha12=1": lambda row: row["alpha12"] == 1,
        "theta=-1": lambda row: row["theta"] == -1,
        "omega=-1": lambda row: row["omega"] == -1,
        "beta22=1": lambda row: row["beta22"] == 1,
        "alpha12=1 and beta22=1": lambda row: row["alpha12"] == 1
        and row["beta22"] == 1,
    }.items():
        fraction, stable_count, total = stable_fraction(rows, condition)
        print(f"{label}: {stable_count}/{total} = {fraction:.2f}")


def main():
    with open(RESULTS_PATH, "r", encoding="utf-8") as file:
        results = json.load(file)

    rows = build_rows(results)

    print_validation_summary(rows)

    plot_alpha12_effect(rows)
    plot_theta_effect(rows)
    plot_omega_effect(rows)
    plot_negative_vs_positive_cross(rows)
    plot_both_negative_vs_both_positive(rows)
    plot_green_blue_beta11(rows)
    plot_alpha12_beta22_interaction(rows)
    plot_both_internalization_effect(rows)


if __name__ == "__main__":
    main()
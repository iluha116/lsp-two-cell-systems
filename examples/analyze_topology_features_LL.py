
import json
import os
from datetime import datetime
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

from examples._common import get_plot_folder


def load_and_parse_data(file_path: str) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Loads the JSON results and extracts topology stats and successful parameters."""
    with open(file_path, "r") as f:
        results = json.load(f)

    topology_data = []
    successful_params = []

    for row in results:
        desc = row["spec"]["descriptor"]
        on_hits = row["on_hits"]
        samples = row["samples"]

        has_alpha_s = desc["a12s"] > 0 or desc["a21s"] > 0
        has_alpha_x = desc["a12x"] > 0 or desc["a21x"] > 0

        topology_data.append({
            "omega": desc["omega"],
            "theta": desc["theta"],
            "has_alpha_S": has_alpha_s,
            "has_alpha_X": has_alpha_x,
            "on_hits": on_hits,
            "success_rate": on_hits / samples
        })

        for param_str in row.get("on_params", []):
            p = json.loads(param_str['params'])
            successful_params.append(p)

    return pd.DataFrame(topology_data), pd.DataFrame(successful_params), parse_beta_data(results)


def plot_feedback_hypothesis(df_topo: pd.DataFrame, save_dir: str):
    """Plots Hypothesis 1: The effect of Omega and Theta feedback loops."""
    plt.figure(figsize=(10, 8))  # Increased figure size

    pivot_feedback = df_topo.pivot_table(
        values="success_rate",
        index="omega",
        columns="theta",
        aggfunc="mean"
    )

    # Added annot_kws to make the numbers inside the heatmap larger
    sns.heatmap(pivot_feedback, annot=True, cmap="YlGnBu", fmt=".1%",
                annot_kws={"size": 16}, cbar_kws={'label': 'Average Success Rate'})

    plt.title("Hypothesis 1: Circuit Stability by Feedback Loop\n(Average % of ON states found)", fontsize=20, pad=15)
    plt.xlabel("Theta (θ) [Cell 2 -> Cell 1]", fontsize=16)
    plt.ylabel("Omega (ω) [Cell 1 -> Cell 2]", fontsize=16)
    plt.gca().invert_yaxis()
    plt.tight_layout()

    file_path = os.path.join(save_dir, "hyp1_feedback_heatmap.png")
    plt.savefig(file_path, dpi=300)
    plt.close()
    print(f"Saved: {file_path}")


def plot_drain_hypothesis(df_topo: pd.DataFrame, save_dir: str):
    """Plots Hypothesis 2: The effect of constant (S) vs proportional (X) drain."""
    plt.figure(figsize=(12, 8))  # Increased figure size

    def categorize_drain(row):
        if row['has_alpha_S'] and row['has_alpha_X']: return "Both S and X"
        if row['has_alpha_S']: return "Only S Drain"
        if row['has_alpha_X']: return "Only X Drain"
        return "No Endocytosis"

    df_topo['Drain_Type'] = df_topo.apply(categorize_drain, axis=1)
    order = ["No Endocytosis", "Only X Drain", "Only S Drain", "Both S and X"]

    sns.barplot(data=df_topo, x="Drain_Type", y="success_rate", order=order, palette="viridis", capsize=.1)

    plt.title("Hypothesis 2: Circuit Robustness by Drain Type\n(Higher bars = easier to find stable parameters)",
              fontsize=20, pad=15)
    plt.ylabel("Average Success Rate (ON hits / 100)", fontsize=16)
    plt.xlabel("Topology Endocytosis Configuration", fontsize=16)
    plt.xticks(fontsize=14)  # Ensure x-axis categories are easily readable
    plt.tight_layout()

    file_path = os.path.join(save_dir, "hyp2_drain_categories.png")
    plt.savefig(file_path, dpi=300)
    plt.close()
    print(f"Saved: {file_path}")


import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns


def plot_parameter_distributions(df_params: pd.DataFrame, save_dir: str):
    """Plots Hypothesis 3: The actual continuous parameter values with Log-Fix and Baselines."""
    plt.figure(figsize=(14, 8))  # Slightly wider to accommodate split violins

    # ---------------------------------------------------------
    # 1. EXTRACT ACTUAL SIMULATION HITS
    # ---------------------------------------------------------
    s_alphas = pd.concat([df_params['alpha12_S'], df_params['alpha21_S']])
    x_alphas = pd.concat([df_params['alpha12_X'], df_params['alpha21_X']])
    betas = pd.concat([df_params['beta12'], df_params['beta21']])

    df_hits = pd.DataFrame({
        'Parameter Value': np.concatenate([s_alphas, x_alphas, betas]),
        'Parameter Type': (['Alpha_S (Stem Drain)'] * len(s_alphas) +
                           ['Alpha_X (Diff Drain)'] * len(x_alphas) +
                           ['Beta (Secretion)'] * len(betas)),
        'Source': 'Simulation Hits'
    })

    # Filter out structural zeroes
    df_hits = df_hits[df_hits['Parameter Value'] > 0]

    # ---------------------------------------------------------
    # 2. GENERATE THE RAW SAMPLER BASELINES
    # ---------------------------------------------------------
    n_samples = 10000

    # Alphas are sampled 10^U(0, 2) -> Range: 1 to 100
    df_control_s = pd.DataFrame({
        'Parameter Value': 10 ** np.random.uniform(0.0, 2.0, n_samples),
        'Parameter Type': 'Alpha_S (Stem Drain)',
        'Source': 'Baseline (Sampler)'
    })

    df_control_x = pd.DataFrame({
        'Parameter Value': 10 ** np.random.uniform(0.0, 2.0, n_samples),
        'Parameter Type': 'Alpha_X (Diff Drain)',
        'Source': 'Baseline (Sampler)'
    })

    # Betas are sampled 10^U(-1, 1) -> Range: 0.1 to 10
    df_control_beta = pd.DataFrame({
        'Parameter Value': 10 ** np.random.uniform(-1.0, 1.0, n_samples),
        'Parameter Type': 'Beta (Secretion)',
        'Source': 'Baseline (Sampler)'
    })

    # Combine everything
    plot_df = pd.concat([df_hits, df_control_s, df_control_x, df_control_beta], ignore_index=True)

    # ---------------------------------------------------------
    # 3. THE VISUAL FIX: Log transform the data directly
    # ---------------------------------------------------------
    plot_df['log10_value'] = np.log10(plot_df['Parameter Value'])

    # ---------------------------------------------------------
    # 4. PLOT THE SPLIT VIOLIN
    # ---------------------------------------------------------
    # Using split=True puts Simulation Hits on the left, and Baseline on the right!
    sns.violinplot(
        data=plot_df,
        x="Parameter Type",
        y="log10_value",
        hue="Source",
        split=True,  # <--- The magic layout switch
        inner="quartile",
        palette={"Simulation Hits": "#4c72b0", "Baseline (Sampler)": "#c44e52"},
        cut=0,
        scale="width"
    )

    # Title and Labels
    plt.title("Hypothesis 3: Continuous Distributions of Successful Parameters\n(Simulation Hits vs Baseline)",
              fontsize=20, pad=15)

    plt.ylabel("Value (Log Scale)", fontsize=16)
    plt.xlabel("")
    plt.xticks(fontsize=15)

    # Override the Y-axis ticks to look like a log scale
    # Our lowest limit is -1 (Beta), highest is +2 (Alphas)
    plt.ylim(-1.2, 2.2)
    plt.yticks([-1.0, 0.0, 1.0, 2.0],
               ['$10^{-1}$ (0.1)', '$10^0$ (1.0)', '$10^1$ (10.0)', '$10^2$ (100.0)'],
               fontsize=14)

    # Add reference lines for the visual centers of the random distributions
    plt.axhline(0.0, color='gray', linestyle='--', alpha=0.4, zorder=0)  # Beta center (1.0)
    plt.axhline(1.0, color='gray', linestyle='--', alpha=0.4, zorder=0)  # Alpha center (10.0)

    # Clean up the legend
    plt.legend(title="", fontsize=14, loc="upper right")
    plt.tight_layout()

    file_path = os.path.join(save_dir, "hyp3_parameter_distributions.png")
    plt.savefig(file_path, dpi=300)
    plt.close()
    print(f"Saved: {file_path}")

def parse_beta_data(results) -> pd.DataFrame:
    beta_data = []

    for row in results:
        desc = row["spec"]["descriptor"]
        omega = desc["omega"]
        theta = desc["theta"]

        for param_str in row.get("on_params", []):
            p = json.loads(param_str["params"])
            # Both betas are required for the circuit to function,
            # so we pool them to see the overall secretion environment.
            beta_data.append({
                "omega": omega,
                "theta": theta,
                "beta_value": p["beta12"]
            })
            beta_data.append({
                "omega": omega,
                "theta": theta,
                "beta_value": p["beta21"]
            })

    return pd.DataFrame(beta_data)




def plot_beta_distributions(df: pd.DataFrame, save_dir):
    """Plots a faceted violin plot of Beta distributions using pre-logged data."""

    df_clean = df[df["beta_value"] > 0].copy()

    # Convert omega and theta to strings for clean categorical plotting
    df_clean["omega"] = df_clean["omega"].astype(str)
    df_clean["theta"] = df_clean["theta"].astype(str)

    # ---------------------------------------------------------
    # 1. GENERATE THE RAW SAMPLER CONTROL DATA
    # ---------------------------------------------------------
    n_samples = 10000
    control_betas = 10 ** np.random.uniform(-1.0, 1.0, n_samples)

    df_control = pd.DataFrame({
        "omega": ["Control"] * n_samples,
        "theta": ["Raw Sampler"] * n_samples,
        "beta_value": control_betas
    })

    df_plot = pd.concat([df_clean, df_control], ignore_index=True)

    # ---------------------------------------------------------
    # 2. THE VISUAL FIX: Log transform the data directly
    # ---------------------------------------------------------
    df_plot["log10_beta"] = np.log10(df_plot["beta_value"])

    col_order = ["-1.0", "0.0", "1.0", "Control"]

    # ---------------------------------------------------------
    # 3. PLOT THE FACET GRID
    # ---------------------------------------------------------
    g = sns.catplot(
        data=df_plot,
        x="theta",
        y="log10_beta",  # Plot the pre-logged data
        col="omega",
        col_order=col_order,
        kind="violin",
        palette="coolwarm",
        cut=0,
        scale="width",
        inner="quartile",
        height=7,
        aspect=0.9
    )

    # Lock the Y-axis to the logged limits (-1 to 1)
    g.set(ylim=(-1.0, 1.0))

    g.set_axis_labels("Theta (θ) [Feedback on Cell 1]", "Successful Beta Values (Log Scale)", fontsize=16)

    for ax, col_name in zip(g.axes.flat, col_order):
        if col_name == "Control":
            ax.set_title("Baseline", size=18, fontweight='bold')
        else:
            ax.set_title(f"Omega (ω) = {col_name}", size=16)

        # The red line is now at log10(1.0) = 0.0
        ax.axhline(0.0, color='red', linestyle='--', linewidth=2.0, alpha=0.7, zorder=0)

        # Override the tick labels to look like a log scale
        ax.set_yticks([-1.0, 0.0, 1.0])
        ax.set_yticklabels(['$10^{-1}$ (0.1)', '$10^0$ (1.0)', '$10^1$ (10.0)'], fontsize=14)

    # Adjust layout and add a larger main title
    g.figure.subplots_adjust(top=0.82)
    g.figure.suptitle(
        "The 'Whisper vs Scream' Phenomenon:\nSuccessful Secretion Rates (β) grouped by Feedback Topology",
        fontsize=22, fontweight='bold')

    output_file = "hyp4_beta_feedback_distribution.png"
    file_path = os.path.join(save_dir, output_file)
    plt.savefig(file_path, dpi=300, bbox_inches="tight")
    print(f"Plot saved successfully as '{file_path}'")

def main():
    """Main orchestrator function."""
    today_plots_folder = get_plot_folder()
    n_samples = 100
    link = "LL"
    cc1 = np.inf
    cc2 = np.inf
    results_file_name = f"{today_plots_folder}/topology_screen_results_n_{n_samples}_{link}_cc1_{cc1}_cc2_{cc2}_base.json"

    print(f"Loading data from {results_file_name}...")
    try:
        df_topo, df_params, beta_data = load_and_parse_data(results_file_name)
    except FileNotFoundError:
        print(f"Error: Could not find '{results_file_name}'. Please check the filename.")
        return
    save_dir = today_plots_folder
    os.makedirs(save_dir, exist_ok=True)

    print(f"Data loaded successfully. Found {len(df_topo)} topologies and {len(df_params)} stable parameter sets.")
    print(f"Saving plots to: {save_dir}/")

    # GLOBAL THEME CHANGE: "talk" automatically scales up all elements, font_scale multiplies it further
    sns.set_theme(style="whitegrid", context="talk", font_scale=1.1)

    # Generate and save all plots
    plot_feedback_hypothesis(df_topo, save_dir)
    plot_drain_hypothesis(df_topo, save_dir)
    plot_parameter_distributions(df_params, save_dir)

    print(f"Extracted {len(beta_data)} successful beta values. Generating plots...")
    plot_beta_distributions(beta_data, save_dir)
    print("Analysis complete!")


if __name__ == "__main__":
    main()
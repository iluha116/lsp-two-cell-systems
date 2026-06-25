import matplotlib.pyplot as plt
import matplotlib.patches as patches
import networkx as nx
import numpy as np
from matplotlib.patches import ArrowStyle
from pathlib import Path

from analysis.stability import UNSTABLE, ON, ON_AND_ON_OFF
from topologies.enumerate import TopologyEnumerator
from topologies.simulations import get_simulation_regime

OUTPUT_DIR = Path(__file__).resolve().parent / "output"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# def draw_circuit_glyph(ax, result):
#     """Draws a stylized miniature circuit diagram on the given matplotlib Axis."""
#     desc = result["spec"].descriptor
#     on_off = result["on_off_hits"]
#     on_only = result["on_hits"]
#     n_samp = result["samples"]
#
#     ax.set_xlim(0, 1)
#     ax.set_ylim(0, 1)
#     ax.axis('off')
#
#     # 1. Background Color based on dominant regime
#     if on_off > 0:
#         bg_color = "#03c1ef"  # blue for ON-OFF bistability
#         alpha = max(0.1, 0.6 * (on_off / n_samp))
#     elif on_only > 0:
#         bg_color = "#03ff3f"  # green for ON monostability
#         alpha = max(0.1, 0.6 * (on_only / n_samp))
#     else:
#         bg_color = "#ffffff"  # white for OFF / Unstable
#         alpha = 0.2
#
#     ax.add_patch(patches.Rectangle((0, 0), 1, 1, facecolor=bg_color, alpha=alpha, transform=ax.transAxes))
#
#     # 2. Nodes (Cells)
#     ax.text(0.25, 0.5, "1", ha="center", va="center", size=10, weight="bold",
#             bbox=dict(boxstyle="circle,pad=0.2", fc="white", ec="black"))
#     ax.text(0.75, 0.5, "2", ha="center", va="center", size=10, weight="bold",
#             bbox=dict(boxstyle="circle,pad=0.2", fc="white", ec="black"))
#
#     # 3. Growth Factors (Main Secretion Lines)
#     # GF12 (Top line)
#     if desc["beta12"] > 0:
#         ax.annotate("", xy=(0.65, 0.7), xytext=(0.35, 0.7),
#                     arrowprops=dict(arrowstyle="->", lw=1.2, color="black"))
#         if desc["alpha12"] > 0:
#             ax.text(0.65, 0.8, "E", color="red", size=8, ha="center", weight="bold")
#
#     # GF21 (Bottom line - X2 always secretes in this framework)
#     ax.annotate("", xy=(0.35, 0.3), xytext=(0.65, 0.3),
#                 arrowprops=dict(arrowstyle="->", lw=1.2, color="black"))
#     if desc["alpha21"] > 0:
#         ax.text(0.35, 0.2, "E", color="red", size=8, ha="center", weight="bold")
#
#     # Autocrine beta11
#     if desc["beta11"] > 0:
#         ax.annotate("", xy=(0.15, 0.6), xytext=(0.15, 0.4),
#                     arrowprops=dict(arrowstyle="->", lw=1.2, color="black", connectionstyle="arc3,rad=-1.5"))
#
#     # 4. Cross-Regulation (Dashed lines)
#     # Theta: C21 regulates X1's production of C12
#     if desc["theta"] == 1:
#         ax.annotate("", xy=(0.25, 0.65), xytext=(0.4, 0.35),
#                     arrowprops=dict(arrowstyle="->", lw=1.5, color="green", ls="--"))
#     elif desc["theta"] == -1:
#         ax.annotate("", xy=(0.25, 0.65), xytext=(0.4, 0.35),
#                     arrowprops=dict(arrowstyle="-[", lw=1.5, color="red", ls="--"))
#
#     # Omega: C12 regulates X2's production of C21
#     if desc["omega"] == 1:
#         ax.annotate("", xy=(0.75, 0.35), xytext=(0.6, 0.65),
#                     arrowprops=dict(arrowstyle="->", lw=1.5, color="green", ls="--"))
#     elif desc["omega"] == -1:
#         ax.annotate("", xy=(0.75, 0.35), xytext=(0.6, 0.65),
#                     arrowprops=dict(arrowstyle="-[", lw=1.5, color="red", ls="--"))
#
#     # 5. Robustness Text
#     ax.text(0.5, 0.05, f"ON-OFF: {on_off}/{n_samp}\nON: {on_only}/{n_samp}",
#             ha="center", va="bottom", size=7, family="monospace")


ON_AND_ON_OFF_COLOR = "#03ff3f"
ON_COLOR = "#03c1ef"
UNSTABLE_COLOR = "#ffffff"
def get_simulation_color(regime):
    if regime == ON_AND_ON_OFF:
        bg_color = ON_AND_ON_OFF_COLOR  # blue for ON-OFF bistability
    elif regime == ON:
        bg_color = ON_COLOR  # green for ON monostability
    else:
        bg_color =  UNSTABLE_COLOR # white for OFF / Unstable
    return bg_color

def get_alpha(n_hits,total_samples):
    return max(0.1, 0.6 * (n_hits / total_samples))
def draw_SS_circuit_network(ax, result, bg_color, alpha, enumerator:TopologyEnumerator):
    """Draws the circuit using NetworkX with optional invisible regulation nodes."""
    params = enumerator.name_to_params_dict(result["spec"]["name"])
    ax.add_patch(patches.Rectangle((0, 0), 1, 1, facecolor=bg_color, alpha=alpha, transform=ax.transAxes, zorder=-1))

    # 2. Build the Graph
    G = nx.MultiDiGraph()
    pos = {
        "X1": (-0.4, 0.0),
        "X2": (0.4, 0.0),
        "C12":(0, -0.5),
        "C21": (0, 0.5),
        "K": (-1, 0.0)
    }

    # Core nodes
    G.add_node("X1")
    G.add_node("X2")
    G.add_node("C12")
    G.add_node("C21")
    G.add_node("K")
    # Secretion Edges

    G.add_edge("X2", "X1",rad=0.8, sign="activation")
    G.add_edge("X1", "X2",rad=0.8, sign="activation")
    G.add_edge("K", "X1", rad=0.0, sign="inhibition")
    if params['b22'] > 0:
        G.add_edge("X2", "C12",rad=-0.5, sign="activation")
    if params['b11'] > 0:
        G.add_edge("X1", "C21",rad=-0.5, sign="activation")
    if params['a21'] > 0:
        G.add_edge("X1", "C21",rad=-0.8, sign="inhibition")
    if params['a12'] > 0:
        G.add_edge("X2", "C12",rad=-0.8, sign="inhibition")

    # Cross-Regulation (Invisible Nodes)
    if params['theta'] != 0:
        # G.add_node("Theta")
        # pos["Theta"] = (0.0, 0.4)  # Routes above the cells
        # C21 (from X2) goes to Theta, then Theta regulates X1
        # G.add_edge("CX2", "Theta", sign="activation")
        G.add_edge("C21", "C12",  rad=0.2, sign="activation" if params['theta'] == 1 else "inhibition")

    if params['omega'] != 0:
        # G.add_node("Omega")
        # pos["Omega"] = (0.0, -0.4)  # Routes below the cells
        # C12 (from X1) goes to Omega, then Omega regulates X2
        # G.add_edge("X1", "Omega", sign="activation")
        G.add_edge("C12", "C21", rad=0.2, sign="activation" if params['omega'] == 1 else "inhibition")

    # 3. Draw Visible Nodes
    nx.draw_networkx_nodes(
        G, pos,
        nodelist=["X1", "X2", "C12","C21",],
        # node_color=["salmon", "lightblue"],
        node_size=[600,600,250,250],
        edgecolors="black",
        node_color="white",
        ax=ax
    )

    nx.draw_networkx_labels(G, pos,  ax=ax, font_size=7, font_weight="bold")

    # 4. Draw Edges dynamically
    for u, v, key, data in G.edges(keys=True, data=True):
        if data["sign"] == "activation":
            style = ArrowStyle.CurveFilledB(head_width=0.4, head_length=0.4)
            color = "blue"
        else:
            style = ArrowStyle.BarAB(widthA=0, widthB=0.4)
            color = "red"

        # Curve logic
        rad = data["rad"]

        connection_style = f"arc3,rad={rad}"

        nx.draw_networkx_edges(
            G, pos,
            edgelist=[(u, v)],
            edge_color=color,
            arrowstyle=style,
            min_source_margin=10,
            min_target_margin=13,
            width=3,
            connectionstyle=connection_style,
            ax=ax
        )

    # 6. Formatting & Text
    ax.set_xlim(-0.7, 0.7)
    ax.set_ylim(-0.8, 0.8)
    ax.axis("off")

def draw_LL_circuit_network(ax, result, bg_color, alpha, enumerator:TopologyEnumerator):
    """Draws the circuit using NetworkX with optional invisible regulation nodes."""
    params = enumerator.name_to_params_dict(result["spec"]["name"])
    ax.add_patch(patches.Rectangle((0, 0), 1, 1, facecolor=bg_color, alpha=alpha, transform=ax.transAxes, zorder=-1))

    # 2. Build the Graph
    G = nx.MultiDiGraph()
    pos = {
        "X1": (-0.4, 0.0),
        "SX1": (-0.2, 0.0),
        "X2": (0.4, 0.0),
        "SX2": (0.2, 0.0),
        "S": (0, 0.0),
        "C12":(0, -0.4),
        "C21": (0, 0.4),
        # "K": (-1, 0.0)
    }
    for node in pos:
        G.add_node(node)

    G.add_edge("S", "X1",rad=0, sign="activation")
    G.add_edge("S", "X2",rad=0, sign="activation")
    G.add_edge("X1", "C12",rad=0.8, sign="activation")
    G.add_edge("X2", "C21",rad=0.8, sign="activation")
    G.add_edge("C12", "SX2", rad=0.4, sign="activation")
    G.add_edge("C21", "SX1",rad=0.4, sign="activation")
    # G.add_edge("K", "X1", rad=0.0, sign="inhibition")
    if params['a21x'] > 0:
        G.add_edge("X1", "C21",rad=-0.8, sign="inhibition")
    if params['a12x'] > 0:
        G.add_edge("X2", "C12",rad=-0.8, sign="inhibition")
    if params['a21s'] > 0:
        G.add_edge("S", "C21",rad=0, sign="inhibition")
    if params['a12s'] > 0:
        G.add_edge("S", "C12",rad=0, sign="inhibition")
    # Cross-Regulation (Invisible Nodes)
    if params['theta'] != 0:
        # G.add_node("Theta")
        # pos["Theta"] = (0.0, 0.4)  # Routes above the cells
        # C21 (from X2) goes to Theta, then Theta regulates X1
        # G.add_edge("CX2", "Theta", sign="activation")
        G.add_edge("C21", "C12",  rad=2, sign="activation" if params['theta'] == 1 else "inhibition")

    if params['omega'] != 0:
        # G.add_node("Omega")
        # pos["Omega"] = (0.0, -0.4)  # Routes below the cells
        # C12 (from X1) goes to Omega, then Omega regulates X2
        # G.add_edge("X1", "Omega", sign="activation")
        G.add_edge("C12", "C21", rad=2, sign="activation" if params['omega'] == 1 else "inhibition")

    # 3. Draw Visible Nodes
    nx.draw_networkx_nodes(
        G, pos,
        nodelist=["X1", "X2", "S", "C12","C21"],
        # node_color=["salmon", "lightblue"],
        node_size=[500,500,350, 200,200],
        edgecolors="black",
        ax=ax
    )
    visible_labels = {
        "X1": "X1",
        "X2": "X2",
        "S": "S",
        "C12": "C12",
        "C21": "C21"
    }
    nx.draw_networkx_labels(G, pos, labels=visible_labels, ax=ax, font_size=7, font_weight="bold")

    # 4. Draw Edges dynamically
    for u, v, key, data in G.edges(keys=True, data=True):
        if data["sign"] == "activation":
            style = ArrowStyle.CurveFilledB(head_width=0.4, head_length=0.4)
            color = "blue"
        else:
            style = ArrowStyle.BarAB(widthA=0, widthB=0.4)
            color = "red"

        # Curve logic
        rad = data["rad"]

        connection_style = f"arc3,rad={rad}"

        nx.draw_networkx_edges(
            G, pos,
            edgelist=[(u, v)],
            edge_color=color,
            arrowstyle=style,
            min_source_margin=10,
            min_target_margin=11,
            width=1.5,
            connectionstyle=connection_style,
            ax=ax
        )

    # 6. Formatting & Text
    ax.set_xlim(-0.7, 0.7)
    ax.set_ylim(-0.8, 0.8)
    ax.axis("off")


def configure_results_figure(topologies):
    rows = int(np.sqrt(len(topologies)))+2
    columns = int(np.ceil(len(topologies) / rows))
    fig, axes = plt.subplots(rows, columns, figsize=(26, 26))
    fig.subplots_adjust(wspace=0.1, hspace=0.1)
    return fig, axes


def plot_theoretical_topology_grid(results: list, enumerator,draw_circuit_network, n_samples: int):
    """Generates a 12x12 grid containing all 144 topologies."""
    fig, axes = configure_results_figure(results)
    total_on = 0
    total_on_and_on_off = 0
    for ax, res in zip(axes.flat, results):
        regime = res["spec"]["regime"]
        if regime == ON_AND_ON_OFF:
            total_on_and_on_off += 1
        if regime == ON:
            total_on += 1
        bg_color = get_simulation_color(regime)
        alpha = 1
        draw_circuit_network(ax, res, bg_color=bg_color, alpha=alpha, enumerator=enumerator)
        ax.text(0, -0.75,
                res["spec"]["name"],
                ha="center", va="bottom", size=6, family="monospace")
    fig.suptitle(
        f"Original Theoretical of 144 Topological Variants Screen (SS Pair)\nBlue Arrow = Activation | Red Bar = Inhibition | E = Endocytosis",
        fontsize=26, y=0.92)
    print(f"theoretical - total_on_and_on_off- {total_on_and_on_off}, total_on- {total_on}")
    return fig

def plot_simulated_topology_grid(results: list, enumerator:TopologyEnumerator, draw_circuit_network, n_samples: int):
    """Generates a 12x12 grid containing all 144 topologies."""

    fig, axes = configure_results_figure(results)
    total_on = 0
    total_on_and_on_off = 0
    for ax, res in zip(axes.flat, results):
        regime = get_simulation_regime(res)
        bg_color = get_simulation_color(regime)
        if regime == ON_AND_ON_OFF or regime == ON:
            n_hits = res["on_and_on_off_hits"] if regime == ON_AND_ON_OFF else res["on_hits"]
            alpha = get_alpha(n_hits, res["samples"])
            if regime == ON_AND_ON_OFF:
                total_on_and_on_off += 1
            if regime == ON:
                total_on += 1
        else:
            alpha = 1
        draw_circuit_network(ax, res, bg_color=bg_color, alpha=alpha, enumerator=enumerator)

        ax.text(0, 0.6,
                # res["spec"]["name"],
                f"ON-AND-ON-OFF: {res['on_and_on_off_hits']}/{n_samples} \n ON: {res['on_hits']}/{n_samples}",
                ha="center", va="bottom", size=6, family="monospace")
        ax.text(0, -0.75,
                res["spec"]["name"],
                ha="center", va="bottom", size=6, family="monospace")

    fig.suptitle(
        f"144 Topological Variants Screen (SS Pair)\nBlue Arrow = Activation | Red Bar = Inhibition | E = Endocytosis",
        fontsize=26, y=0.92)
    print(f"simulations - total_on_and_on_off- {total_on_and_on_off}, total_on- {total_on}")
    return fig


def save(fig, name: str) -> Path:
    """Save ``fig`` as ``examples/output/{name}.png`` and return the path."""
    path = OUTPUT_DIR / f"{name}.png"
    fig.savefig(path, dpi=130, bbox_inches="tight")
    return path

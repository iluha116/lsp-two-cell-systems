import matplotlib.pyplot as plt
import matplotlib.patches as patches
import networkx as nx
import numpy as np
from matplotlib.patches import ArrowStyle
from pathlib import Path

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

def draw_circuit_networkx(ax, result):
    """Draws the circuit using NetworkX with optional invisible regulation nodes."""
    desc = result["spec"]["descriptor"]
    on_off = result["on_off_hits"]
    on_only = result["on_hits"]
    n_samp = result["samples"]

    # 1. Background Color based on dominant regime
    if on_off > 0:
        bg_color = "#03c1ef"  # blue for ON-OFF bistability
        alpha = max(0.1, 0.6 * (on_off / n_samp))
    elif on_only > 0:
        bg_color = "#03ff3f"  # green for ON monostability
        alpha = max(0.1, 0.6 * (on_only / n_samp))
    else:
        bg_color = "#ffffff"  # white for OFF / Unstable
        alpha = 0.2

    ax.add_patch(patches.Rectangle((0, 0), 1, 1, facecolor=bg_color, alpha=alpha, transform=ax.transAxes, zorder=-1))

    # 2. Build the Graph
    G = nx.DiGraph()
    pos = {
        "X1": (-0.4, 0.0),
        "X2": (0.4, 0.0),
        "C12":(0, -0.4),
        "C21": (0, 0.4),
    }

    # Core nodes
    G.add_node("X1")
    G.add_node("X2")
    G.add_node("C12")
    G.add_node("C21")

    # Secretion Edges


    # X2 always secretes C21 in this model framework

    G.add_edge("X2", "X1", sign="activation")
    G.add_edge("X1", "X2", sign="activation")

    if desc["beta22"] > 0:
        G.add_edge("X2", "X2", sign="activation")
    if desc["beta11"] > 0:
        G.add_edge("X1", "X1", sign="activation")

    # Cross-Regulation (Invisible Nodes)
    if desc["theta"] != 0:
        # G.add_node("Theta")
        # pos["Theta"] = (0.0, 0.4)  # Routes above the cells
        # C21 (from X2) goes to Theta, then Theta regulates X1
        # G.add_edge("CX2", "Theta", sign="activation")
        G.add_edge("C12", "C21", sign="activation" if desc["theta"] == 1 else "inhibition")

    if desc["omega"] != 0:
        # G.add_node("Omega")
        # pos["Omega"] = (0.0, -0.4)  # Routes below the cells
        # C12 (from X1) goes to Omega, then Omega regulates X2
        # G.add_edge("X1", "Omega", sign="activation")
        G.add_edge("C21", "C12", sign="activation" if desc["omega"] == 1 else "inhibition")

    # 3. Draw Visible Nodes
    nx.draw_networkx_nodes(
        G, pos,
        nodelist=["X1", "X2",  "C12","C21",],
        # node_color=["salmon", "lightblue"],
        node_size=[800,800,200,200],
        edgecolors="black",
        ax=ax
    )
    nx.draw_networkx_labels(G, pos,  ax=ax, font_size=12, font_weight="bold")

    # 4. Draw Edges dynamically
    for u, v, data in G.edges(data=True):
        if data["sign"] == "activation":
            style = ArrowStyle.CurveFilledB(head_width=0.4, head_length=0.4)
            color = "blue"
        else:
            style = ArrowStyle.BarAB(widthA=0, widthB=0.4)
            color = "red"

        # Curve logic
        rad = 0.8

        # Curve edges routing through invisible nodes to make them look fluid
        # if "Theta" in (u, v): rad = 0.2
        # if "Omega" in (u, v): rad = 0.2

        connection_style = f"arc3,rad={rad}"

        if u == v:
            # Let networkx handle autocrine self-loops natively
            nx.draw_networkx_edges(
                G, pos,
                edgelist=[(u, v)],
                edge_color=color,
                arrowstyle=style,
                min_source_margin=15,
                min_target_margin=15,
                width=1.5,
                ax=ax
            )
        else:
            nx.draw_networkx_edges(
                G, pos,
                edgelist=[(u, v)],
                edge_color=color,
                arrowstyle=style,
                min_source_margin=15,
                min_target_margin=15,
                width=1.5,
                connectionstyle=connection_style,
                ax=ax
            )

    # 5. Add Endocytosis 'E' Text Markers
    if desc["alpha12"] > 0:
        ax.text(0.4, 0.25, "E", color="red", size=9, weight="bold", ha="center")
    if desc["alpha21"] > 0:
        ax.text(-0.4, -0.25, "E", color="red", size=9, weight="bold", ha="center")

    # 6. Formatting & Text
    ax.set_xlim(-0.7, 0.7)
    ax.set_ylim(-0.8, 0.8)
    ax.axis("off")

    ax.text(0, -0.75,
            result["spec"]["name"],
            # f"ON-OFF: {on_off}/{n_samp}\nON: {on_only}/{n_samp}",
            ha="center", va="bottom", size=8, family="monospace")


def plot_topology_grid(results: list, n_samples: int):
    """Generates a 12x12 grid containing all 144 topologies."""
    rows = int(np.sqrt(len(results)))
    columns = int(np.ceil(len(results) / rows))
    fig, axes = plt.subplots(rows, columns, figsize=(26, 26))
    fig.subplots_adjust(wspace=0.1, hspace=0.1)

    for ax, res in zip(axes.flat, results):
        draw_circuit_networkx(ax, res)

    fig.suptitle(
        f"144 Topological Variants Screen (SS Pair)\nBlue Arrow = Activation | Red Bar = Inhibition | E = Endocytosis",
        fontsize=26, y=0.92)
    return fig

def save(fig, name: str) -> Path:
    """Save ``fig`` as ``examples/output/{name}.png`` and return the path."""
    path = OUTPUT_DIR / f"{name}.png"
    fig.savefig(path, dpi=130, bbox_inches="tight")
    return path

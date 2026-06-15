#pink
from analysis.stability import UNSTABLE, ON_AND_ON_OFF, ON, ON_OFF
from topologies import  SSEnumerator
"""
enumerator = SSEnumerator()

OBSERVED_MF_TOPOLOGY = "w-1_t0_a121_a211_b111_b220"
#🟩 Stable Circuits with ON, ON-OFF, and OFF states (Green)
# - 23 TopologiesThese circuits have valid $C_{12}$ down-regulation,
# no $X_2$ autocrine loop (b22=0), and an active $X_1$ autocrine loop (b11=1).
# (Note: The Pink circuit above makes up the 24th circuit in this mathematical family).
stable_off_on_and_on_off=[
"w-1_t-1_a120_a211_b111_b220",
"w-1_t-1_a120_a210_b111_b220",
"w-1_t-1_a121_a210_b111_b220",
"w-1_t-1_a121_a211_b111_b220",
"w-1_t0_a121_a210_b111_b220",
OBSERVED_MF_TOPOLOGY,
"w-1_t+1_a121_a210_b111_b220",
"w-1_t+1_a121_a211_b111_b220",
"w0_t-1_a120_a210_b111_b220",
"w0_t-1_a120_a211_b111_b220",
"w0_t-1_a121_a210_b111_b220",
"w0_t-1_a121_a211_b111_b220",
"w0_t0_a121_a210_b111_b220",
"w0_t0_a121_a211_b111_b220",
"w0_t+1_a121_a210_b111_b220",
"w0_t+1_a121_a211_b111_b220",
"w+1_t-1_a120_a210_b111_b220",
"w+1_t-1_a120_a211_b111_b220",
"w+1_t-1_a121_a210_b111_b220",
"w+1_t-1_a121_a211_b111_b220",
"w+1_t0_a121_a210_b111_b220",
"w+1_t0_a121_a211_b111_b220",
"w+1_t+1_a121_a210_b111_b220",
"w+1_t+1_a121_a211_b111_b220",
]

#🟦 Stable Circuits with ON and OFF states (Blue) - 24 Topologies
# These circuits have valid down-regulation, but lack the autocrine loop needed for $X_1$ to survive alone (b11=0).
stable_on=[
"w-1_t-1_a120_a210_b110_b220",
"w-1_t-1_a120_a211_b110_b220",
"w-1_t-1_a121_a210_b110_b220",
"w-1_t-1_a121_a211_b110_b220",
"w-1_t0_a121_a210_b110_b220",
"w-1_t0_a121_a211_b110_b220",
"w-1_t+1_a121_a210_b110_b220",
"w-1_t+1_a121_a211_b110_b220",
"w0_t-1_a120_a210_b110_b220",
"w0_t-1_a120_a211_b110_b220",
"w0_t-1_a121_a210_b110_b220",
"w0_t-1_a121_a211_b110_b220",
"w0_t0_a121_a210_b110_b220",
"w0_t0_a121_a211_b110_b220",
"w0_t+1_a121_a210_b110_b220",
"w0_t+1_a121_a211_b110_b220",
"w+1_t-1_a120_a210_b110_b220",
"w+1_t-1_a120_a211_b110_b220",
"w+1_t-1_a121_a210_b110_b220",
"w+1_t-1_a121_a211_b110_b220",
"w+1_t0_a121_a210_b110_b220",
"w+1_t0_a121_a211_b110_b220",
"w+1_t+1_a121_a210_b110_b220",
"w+1_t+1_a121_a211_b110_b220",
]
#⬜ Unstable Circuits (White) - 96 TopologiesThese circuits either fail to down-regulate $C_{12}$ (a12=0 AND t!=-1),
# OR they structurally sabotage themselves by allowing $X_2$ to secrete its own growth factor (b22=1).
# (Listed compactly for readability).Group A: Sabotaged by Autocrine b22=1
# (72 Topologies)Any topology ending in b221 is guaranteed unstable regardless of other parameters.
unstable_group_a=[
"w-1_t-1_a120_a210_b110_b221",
"w-1_t-1_a120_a211_b110_b221",
"w-1_t-1_a121_a210_b110_b221",
"w-1_t-1_a121_a211_b110_b221",
"w-1_t0_a120_a210_b110_b221",
"w-1_t0_a120_a211_b110_b221",
"w-1_t0_a121_a210_b110_b221",
"w-1_t0_a121_a211_b110_b221",
"w-1_t+1_a120_a210_b110_b221",
"w-1_t+1_a120_a211_b110_b221",
"w-1_t+1_a121_a210_b110_b221",
"w-1_t+1_a121_a211_b110_b221",
"w0_t-1_a120_a210_b110_b221",
"w0_t-1_a120_a211_b110_b221",
"w0_t-1_a121_a210_b110_b221",
"w0_t-1_a121_a211_b110_b221",
"w0_t0_a120_a210_b110_b221",
"w0_t0_a120_a211_b110_b221",
"w0_t0_a121_a210_b110_b221",
"w0_t0_a121_a211_b110_b221",
"w0_t+1_a120_a210_b110_b221",
"w0_t+1_a120_a211_b110_b221",
"w0_t+1_a121_a210_b110_b221",
"w0_t+1_a121_a211_b110_b221",
"w+1_t-1_a120_a210_b110_b221",
"w+1_t-1_a120_a211_b110_b221",
"w+1_t-1_a121_a210_b110_b221",
"w+1_t-1_a121_a211_b110_b221",
"w+1_t0_a120_a210_b110_b221",
"w+1_t0_a120_a211_b110_b221",
"w+1_t0_a121_a210_b110_b221",
"w+1_t0_a121_a211_b110_b221",
"w+1_t+1_a120_a210_b110_b221",
"w+1_t+1_a120_a211_b110_b221",
"w+1_t+1_a121_a210_b110_b221",
"w+1_t+1_a121_a211_b110_b221",
# (Note: The above 36 repeat exactly with b111 instead of b110)
"w-1_t-1_a120_a210_b111_b221",
"w-1_t-1_a120_a211_b111_b221",
"w-1_t-1_a121_a210_b111_b221",
"w-1_t-1_a121_a211_b111_b221",
"w-1_t0_a120_a210_b111_b221",
"w-1_t0_a120_a211_b111_b221",
"w-1_t0_a121_a210_b111_b221",
"w-1_t0_a121_a211_b111_b221",
"w-1_t+1_a120_a210_b111_b221",
"w-1_t+1_a120_a211_b111_b221",
"w-1_t+1_a121_a210_b111_b221",
"w-1_t+1_a121_a211_b111_b221",
"w0_t-1_a120_a210_b111_b221",
"w0_t-1_a120_a211_b111_b221",
"w0_t-1_a121_a210_b111_b221",
"w0_t-1_a121_a211_b111_b221",
"w0_t0_a120_a210_b111_b221",
"w0_t0_a120_a211_b111_b221",
"w0_t0_a121_a210_b111_b221",
"w0_t0_a121_a211_b111_b221",
"w0_t+1_a120_a210_b111_b221",
"w0_t+1_a120_a211_b111_b221",
"w0_t+1_a121_a210_b111_b221",
"w0_t+1_a121_a211_b111_b221",
"w+1_t-1_a120_a210_b111_b221",
"w+1_t-1_a120_a211_b111_b221",
"w+1_t-1_a121_a210_b111_b221",
"w+1_t-1_a121_a211_b111_b221",
"w+1_t0_a120_a210_b111_b221",
"w+1_t0_a120_a211_b111_b221",
"w+1_t0_a121_a210_b111_b221",
"w+1_t0_a121_a211_b111_b221",
"w+1_t+1_a120_a210_b111_b221",
"w+1_t+1_a120_a211_b111_b221",
"w+1_t+1_a121_a210_b111_b221",
"w+1_t+1_a121_a211_b111_b221",
]
#Group B: Sabotaged by Lack of Down-Regulation (24 Topologies)
#These have b22=0 but fail because a12=0 AND t!=-1.
unstable_group_b=[
"w-1_t0_a120_a210_b110_b220",
"w-1_t0_a120_a211_b110_b220",
"w-1_t+1_a120_a210_b110_b220",
"w-1_t+1_a120_a211_b110_b220",
"w0_t0_a120_a210_b110_b220",
"w0_t0_a120_a211_b110_b220",
"w0_t+1_a120_a210_b110_b220",
"w0_t+1_a120_a211_b110_b220",
"w+1_t0_a120_a210_b110_b220",
"w+1_t0_a120_a211_b110_b220",
"w+1_t+1_a120_a210_b110_b220",
"w+1_t+1_a120_a211_b110_b220",
"w-1_t0_a120_a210_b111_b220",
"w-1_t0_a120_a211_b111_b220",
"w-1_t+1_a120_a210_b111_b220",
"w-1_t+1_a120_a211_b111_b220",
"w0_t0_a120_a210_b111_b220",
"w0_t0_a120_a211_b111_b220",
"w0_t+1_a120_a210_b111_b220",
"w0_t+1_a120_a211_b111_b220",
"w+1_t0_a120_a210_b111_b220",
"w+1_t0_a120_a211_b111_b220",
"w+1_t+1_a120_a210_b111_b220",
"w+1_t+1_a120_a211_b111_b220",
]

# You can instantly upgrade your dictionary like this:
THEORETICAL_TOPOLOGIES = enumerator.sort_results([{
        "spec":{
            "name": topo,
            "regime": regime
        }
    }
    for topo, regime in {
        **{topology:ON_AND_ON_OFF for topology in stable_off_on_and_on_off},
        **{topology: ON for topology in stable_on},
        **{topology: UNSTABLE for topology in unstable_group_a},
        **{topology: UNSTABLE for topology in unstable_group_b},
    }.items()
])
"""
import pandas as pd

from analysis.stability import UNSTABLE, ON_AND_ON_OFF, ON
from topologies import SSEnumerator


TOPOLOGY_CSV = "../../examples/adler_figS2_144_topology_parameter_strings.csv"

OBSERVED_MF_TOPOLOGY = "w-1_t0_a121_a211_b111_b220"

enumerator = SSEnumerator()


def normalize_topology_name(name: str) -> str:
    name = name.replace("w1_", "w+1_")
    name = name.replace("_t1_", "_t+1_")
    return name


def load_adler_topologies_visual_order(csv_path=TOPOLOGY_CSV):
    df = pd.read_csv(csv_path)

    required_cols = {"figure_order", "topology_id", "classification"}
    missing_cols = required_cols - set(df.columns)
    if missing_cols:
        raise ValueError(f"CSV is missing required columns: {missing_cols}")

    df["topology_id"] = df["topology_id"].apply(normalize_topology_name)

    # This is the important part:
    # keep the original visual order from the PNAS-like CSV
    df = df.sort_values("figure_order")

    classification_to_regime = {
        "white_not_stable": UNSTABLE,
        "blue_ON_OFF": ON,
        "green_ON_ONOFF_OFF": ON_AND_ON_OFF,
        "purple_observed_FB_MP": ON_AND_ON_OFF,
    }

    unknown_classes = set(df["classification"]) - set(classification_to_regime)
    if unknown_classes:
        raise ValueError(f"Unknown classification values in CSV: {unknown_classes}")

    theoretical_topologies = [
        {
            "spec": {
                "name": row["topology_id"],
                "regime": classification_to_regime[row["classification"]],
            }
        }
        for _, row in df.iterrows()
    ]

    print(f"Loaded {len(theoretical_topologies)} topologies in CSV visual order")
    return theoretical_topologies


THEORETICAL_TOPOLOGIES = load_adler_topologies_visual_order()
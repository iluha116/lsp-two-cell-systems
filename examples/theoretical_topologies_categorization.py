#pink
from analysis.stability import UNSTABLE, ON_AND_ON_OFF, ON, ON_OFF
from topologies import  SSEnumerator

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
stable_on_off=[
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
        **{topology: ON_OFF for topology in stable_on_off},
        **{topology: UNSTABLE for topology in unstable_group_a},
        **{topology: UNSTABLE for topology in unstable_group_b},
    }.items()
])
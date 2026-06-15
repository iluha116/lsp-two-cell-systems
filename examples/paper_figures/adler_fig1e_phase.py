"""Reproduce Adler Fig 1E: phase portrait with three trajectories.

Now implemented using the generalized L-S-P PairCircuit (S-S topology).
Parameters: ω=-1, θ=0, α21=10, α12=1, β12=3.4, β11=6.8, μ=1, λ1=3.7, λ2=2.2.
"""

from __future__ import annotations

from scipy.special import lmbda

from cellcircuit.core import AdlerParams, integrate_field_qss
from cellcircuit.lsp import PairCircuit, Stable
from cellcircuit.viz import phase_portrait, overlay_trajectory
from lsp.pair import SSCircuit
from viz import plot_phase_diagram
from _figures_common import save
import numpy as np


def main():
    # params = AdlerParams(omega=0,theta=0,alpha21=0,alpha12=7.5,beta12=8.27,beta11=0.32,beta22=0.27,mu=1,lam1=2.91,lam2=9.12)  # canonical interaction defaults
    params =     AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=6.335761215405107, beta12=7.562347666430504,
                beta11=6.039423018255569, beta22=0.27147512601244644, mu=1.0, lam1=3.255309262004694,
                lam2=5.666772096742802)
    # for i,params in enumerate([
    # AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=90.71341321016443, beta12=1.172015603988471,
    #             beta11=2.427636984070791, beta22=7.1993081583924114, mu=1.0, lam1=4.851308035954695,
    #             lam2=6.836742461580724),
    # AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=6.335761215405107, beta12=7.562347666430504,
    #             beta11=6.039423018255569, beta22=0.27147512601244644, mu=1.0, lam1=3.255309262004694,
    #             lam2=5.666772096742802),
    # AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=61.00475584434689, beta12=1.3274817046217642,
    #             beta11=3.997754023729114, beta22=1.044707350758128, mu=1.0, lam1=9.02413182846872,
    #             lam2=2.164652156941382),
    # AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=3.3568911131863803, beta12=1.5722168544401764,
    #             beta11=6.239588970766922, beta22=0.30764045957484654, mu=1.0, lam1=2.8800677344113073,
    #             lam2=5.693799907716984),
    # AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=2.837334905212162, beta12=1.3165194588817135,
    #             beta11=7.6866039787250005, beta22=0.1757106541091961, mu=1.0, lam1=7.31228431259437,
    #             lam2=2.87728196041149),
    # AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=1.4162630500341677, beta12=0.9136004003369533,
    #             beta11=7.973873164021794, beta22=0.14124218623233736, mu=1.0, lam1=3.3305822428693794,
    #             lam2=3.0099080262135454),
    # AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=97.99279319990278, beta12=7.273754776147141,
    #             beta11=6.578715630414243, beta22=8.328201778846115, mu=1.0, lam1=5.638120046800255,
    #             lam2=5.8732014738137535),
    # AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=37.101003754621864, beta12=0.9225407741206701,
    #             beta11=7.797817062193031, beta22=1.7780058739380955, mu=1.0, lam1=5.726361044562994,
    #             lam2=2.9723417804921644),
    # AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=45.771703181129595, beta12=0.7310742144743334,
    #             beta11=9.302518320214308, beta22=3.928636751132073, mu=1.0, lam1=9.142867993608412,
    #             lam2=5.965056847161981),
    # AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=2.159128316169249, beta12=0.827519760019039,
    #             beta11=7.031779070184439, beta22=0.22860436274695872, mu=1.0, lam1=5.153264584240177,
    #             lam2=4.199990904623401),
    # AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=18.79038226500541, beta12=3.1072031043094954,
    #             beta11=5.116620888704961, beta22=1.9668061619414678, mu=1.0, lam1=3.3188085053075236,
    #             lam2=8.695785213424193),
    # AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=27.494207300559307, beta12=9.690268063836688,
    #             beta11=2.436522231466794, beta22=0.5253581656326711, mu=1.0, lam1=8.010852775707232,
    #             lam2=8.744521675482442),
    # AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=68.64010336657283, beta12=6.279818252715067,
    #             beta11=3.2246647621654594, beta22=0.18033630941157544, mu=1.0, lam1=7.620843923292309,
    #             lam2=4.408130135615888),
    # AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=92.55282627387999, beta12=0.9580228995606292,
    #             beta11=2.7123416893449774, beta22=0.8696865778183656, mu=1.0, lam1=4.845252811416498,
    #             lam2=9.847838807956183),
    # AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=52.53690266573485, beta12=4.439067359717178,
    #             beta11=9.188610451104896, beta22=0.3857456518867177, mu=1.0, lam1=6.823649667122979,
    #             lam2=8.036487211092858),
    # AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=44.93439504959887, beta12=1.555478455792189,
    #             beta11=6.614136982182445, beta22=2.709627125534579, mu=1.0, lam1=6.279698585665827,
    #             lam2=6.400972986661109),

    # for i, params in enumerate([
    # AdlerParams(omega=0, theta=-1, alpha21=0.0, alpha12=4.123525177671046, beta12=2.2021808974135273,
    #             beta11=0.7334241994011482, beta22=0.12023981814629409, mu=1.0, lam1=4.789183848085785,
    #             lam2=4.18714605387294),
    # AdlerParams(omega=0, theta=-1, alpha21=0.0, alpha12=32.08634169733116, beta12=6.803316519907996,
    #             beta11=0.3328046797744956, beta22=0.20992238395141333, mu=1.0, lam1=7.836276602060103,
    #             lam2=9.914467431768152),
    # AdlerParams(omega=0, theta=-1, alpha21=0.0, alpha12=25.160860936084475, beta12=7.366114146811339,
    #             beta11=0.8213567670913501, beta22=0.6154365301040576, mu=1.0, lam1=5.508508149616667,
    #             lam2=6.835843830934611),
    # AdlerParams(omega=0, theta=-1, alpha21=0.0, alpha12=1.2418201984859882, beta12=3.1943779226503937,
    #             beta11=1.4097383556292162, beta22=0.1512106443049002, mu=1.0, lam1=9.841215661429835,
    #             lam2=5.2650659131905195),
    # AdlerParams(omega=0, theta=-1, alpha21=0.0, alpha12=45.86200294672957, beta12=9.6766872577755,
    #             beta11=0.9948879801581428, beta22=3.337214364932647, mu=1.0, lam1=6.095629875819154,
    #             lam2=5.760629665066901),
    #         AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=7.14156858736442, beta12=4.989656211615948,
    #                     beta11=1.145677556470546, beta22=0.5014141884151626, mu=1.0, lam1=5.260565059983717,
    #                     lam2=3.7972528883019283),
    #         AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=39.03607660115969, beta12=4.299446932119962,
    #                     beta11=0.6335538391455482, beta22=1.0680337623155174, mu=1.0, lam1=4.681092820278435,
    #                     lam2=6.786577648107267),
    #         AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=19.949981904640218, beta12=3.8585912881014366,
    #                     beta11=0.2544435616576805, beta22=3.0923004325290937, mu=1.0, lam1=4.228212135539543,
    #                     lam2=4.96889151205075),
    #         AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=31.84918695601761, beta12=2.991253424369721,
    #                     beta11=4.101044914227782, beta22=1.194490758969293, mu=1.0, lam1=3.0136118436505868,
    #                     lam2=7.9997922291160535),
    #         AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=32.719513067093374, beta12=5.241944180079684,
    #                     beta11=0.6108348434692225, beta22=1.219053937263477, mu=1.0, lam1=4.525492457290593,
    #                     lam2=7.323866509500184),
    # ]):
    i=-1
    # 1. Build the S-S circuit using the generalized cell strategies.
    # We must explicitly map lam1 and lam2 since the second cell grows slower.
    cell1 = Stable(lam=params.lam1)
    cell2 = Stable(lam=params.lam2, carrying=np.inf)
    circuit = SSCircuit(cell1, cell2, params)
    x1_range = (-0.02, 4)
    x2_range = (-0.02, 4)
    ax = plot_phase_diagram(circuit, title="Adler Fig 1E (S-S Topology) — phase portrait", x1_range=x1_range, x2_range=x2_range)
    path = save(ax.figure, f"adler_fig1e_phase_ss_specific_chosen_alpha_{i}")
    print(f"Saved: {path}")

if __name__ == "__main__":
    main()
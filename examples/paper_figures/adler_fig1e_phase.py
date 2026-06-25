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

from viz.phase import plot_nullclines


def main():
    params = AdlerParams(beta22=0)
    topology_name= "w0_t0_a121_a210_b111_b221"
    # params = AdlerParams(omega=0,theta=0,alpha21=0,alpha12=7.5,beta12=8.27,beta11=0.32,beta22=0.27,mu=1,lam1=2.91,lam2=9.12)  # canonical interaction defaults
    # params =     AdlerParams(omega=0, theta=0, alpha21=0.0, alpha12=6.335761215405107, beta12=7.562347666430504,
    #             beta11=6.039423018255569, beta22=0.27147512601244644, mu=1.0, lam1=3.255309262004694,
    #             lam2=5.666772096742802)
    for i,params in enumerate([
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=32.341649343484804, beta12=5.91590790484012,
                    beta11=0.2153085832018122, beta22=0.28755841760144935, mu=1.0, lam1=9.026444103457958,
                    lam2=3.1810298218841435),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=29.941351544279502, beta12=4.406816932451293,
                    beta11=1.194285232591178, beta22=1.3967601378511905, mu=1.0, lam1=4.010582442790222,
                    lam2=6.517318494127203),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=28.57551677071257, beta12=2.026062650624662,
                    beta11=0.26460035214257616, beta22=0.12746992671851867, mu=1.0, lam1=8.001929755880568,
                    lam2=9.099011931512504),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=3.404187412169652, beta12=8.85145069545698,
                    beta11=0.12640079798740284, beta22=0.8169386227821306, mu=1.0, lam1=9.42175267543766,
                    lam2=2.048696506679639),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=9.503627052165976, beta12=2.6217968723396003,
                    beta11=0.2546630822994376, beta22=0.40233862797620806, mu=1.0, lam1=7.65929897760182,
                    lam2=7.3580892490829415),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=31.369224139702506, beta12=2.463576671104527,
                    beta11=0.3705755835058038, beta22=0.9340243996168703, mu=1.0, lam1=9.495239354340875,
                    lam2=5.112728569024422),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=49.19849559997343, beta12=4.675055637123149,
                    beta11=0.15833292770933027, beta22=0.326670687618653, mu=1.0, lam1=9.640122875294598,
                    lam2=8.169571286480174),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=3.383684230836739, beta12=0.7288972427777304,
                    beta11=0.6982510958661213, beta22=0.38047993948625963, mu=1.0, lam1=6.506584871143734,
                    lam2=5.287106795022573),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=16.318847237349875, beta12=6.6794310231690845,
                    beta11=0.6656711130319355, beta22=0.10236219945442146, mu=1.0, lam1=5.197663340637525,
                    lam2=6.741593865611179),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=11.915723379493585, beta12=9.789216974930397,
                    beta11=0.5100808357650088, beta22=0.9727635657638624, mu=1.0, lam1=8.920801839129402,
                    lam2=4.849391745885954),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=2.5854534208913895, beta12=1.8194919059539156,
                    beta11=0.660553787027177, beta22=0.1414417315189973, mu=1.0, lam1=3.0691630520833417,
                    lam2=9.662252109596132),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=3.653844176153683, beta12=2.01161867001854,
                    beta11=1.2011164914792696, beta22=0.12537552385234602, mu=1.0, lam1=9.916830644269142,
                    lam2=4.568140808984399),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=82.48281820071213, beta12=1.4087283291275545,
                    beta11=3.367723197622139, beta22=0.10342703978734517, mu=1.0, lam1=4.9269799644376535,
                    lam2=9.979325386091672),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=22.07911503093826, beta12=2.8830700960802225,
                    beta11=5.064328291829985, beta22=2.425244940608384, mu=1.0, lam1=6.566327072305786,
                    lam2=5.083587968977703),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=40.534853228134054, beta12=1.0217306826168269,
                    beta11=3.4044325778529063, beta22=0.23155088099437854, mu=1.0, lam1=7.843686568116172,
                    lam2=8.247160630515115),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=9.58780851745595, beta12=7.428213468226002,
                    beta11=7.446612129026304, beta22=2.002423254793304, mu=1.0, lam1=2.8961928856518844,
                    lam2=3.402801347997384),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=82.89359204707259, beta12=8.612384729202216,
                    beta11=1.8385341617148199, beta22=2.2722763937070103, mu=1.0, lam1=5.268642216258896,
                    lam2=8.752676665970137),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=84.86349984251062, beta12=2.5479000838545516,
                    beta11=1.9375198599785945, beta22=0.6170163342266085, mu=1.0, lam1=6.1305559404567305,
                    lam2=7.350551377916655),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=85.02572088049043, beta12=5.59383840991877,
                    beta11=2.858212950749509, beta22=0.8933962169718015, mu=1.0, lam1=9.959464830331779,
                    lam2=2.509040872258236),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=37.21284867184, beta12=1.7007622411148804,
                    beta11=2.8457746990267037, beta22=1.2793556008662756, mu=1.0, lam1=6.0312086300651675,
                    lam2=9.446795759378194),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=6.739954504858563, beta12=9.547218941121827,
                    beta11=8.212809018349637, beta22=0.11699596780583656, mu=1.0, lam1=8.649938846369029,
                    lam2=7.5032500737248276),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=75.60833965752369, beta12=1.3651472494054468,
                    beta11=9.06229135782736, beta22=5.390909318255354, mu=1.0, lam1=6.737903638990243,
                    lam2=3.0314791013197686),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=19.31522321027177, beta12=6.6921491065657115,
                    beta11=1.2316595324449586, beta22=1.1948783676037766, mu=1.0, lam1=8.328045910015168,
                    lam2=6.083430220844079),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=17.192783202225577, beta12=2.4221948775604507,
                    beta11=4.586741241322542, beta22=0.6381031105108721, mu=1.0, lam1=3.8468649729138713,
                    lam2=5.867641993229175),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=93.48085751845409, beta12=9.841626129112328,
                    beta11=3.21508443867916, beta22=1.6988459491731092, mu=1.0, lam1=5.524931520068782,
                    lam2=7.2130730180134455),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=25.373062207352127, beta12=9.867087478462539,
                    beta11=3.8512640664393922, beta22=1.014530157643589, mu=1.0, lam1=8.551861532442004,
                    lam2=7.936011728876136),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=37.821025091436084, beta12=1.5844816515231992,
                    beta11=1.5874790819533242, beta22=0.12184566770374126, mu=1.0, lam1=8.88298684624181,
                    lam2=6.426550531746933),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=94.80166221552366, beta12=4.965398290554993,
                    beta11=3.7840234591118564, beta22=1.3740517560620773, mu=1.0, lam1=8.285625936442695,
                    lam2=3.8998910652049092),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=17.16625934696249, beta12=0.4078365805086871,
                    beta11=1.3913479959738733, beta22=0.33579552146066277, mu=1.0, lam1=4.776779112973068,
                    lam2=8.728844696295258),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=5.583017772112395, beta12=1.4138127815441033,
                    beta11=1.4212610094030196, beta22=0.9398445507936092, mu=1.0, lam1=6.362287335619755,
                    lam2=4.624431692233551),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=23.412723328390182, beta12=2.549330007573968,
                    beta11=3.2004389275045773, beta22=0.5058694148432056, mu=1.0, lam1=4.7628757416337315,
                    lam2=7.790613067293629),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=58.06533874785054, beta12=1.8613101972993944,
                    beta11=5.04517653065224, beta22=0.2478843836785731, mu=1.0, lam1=7.989637717807244,
                    lam2=8.91093553397733),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=5.603310373827846, beta12=0.7877367401426028,
                    beta11=3.4230963025583687, beta22=0.3759175187535267, mu=1.0, lam1=9.422833668518082,
                    lam2=4.946628776251412),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=52.58556731725141, beta12=1.6071028383530195,
                    beta11=3.966128893530146, beta22=0.22203467782733338, mu=1.0, lam1=4.018435910966518,
                    lam2=7.726080856645909),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=36.24845049715663, beta12=1.0555230029981262,
                    beta11=1.071621576826327, beta22=0.5997995933515781, mu=1.0, lam1=8.37678381680048,
                    lam2=6.451225655422846),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=34.10549564933964, beta12=0.9979686828218801,
                    beta11=1.3051917649039102, beta22=0.12786898535289523, mu=1.0, lam1=8.356806341376203,
                    lam2=5.861280615220367),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=57.95543523980332, beta12=1.0987757374269984,
                    beta11=2.0909956580333895, beta22=1.1551765825509435, mu=1.0, lam1=5.1288118311083535,
                    lam2=2.692800194885219),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=88.21504731077833, beta12=2.9635753580918904,
                    beta11=2.8894385672746545, beta22=3.466190421426053, mu=1.0, lam1=6.6017063327649765,
                    lam2=4.403375473707407),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=61.8729860371227, beta12=0.39101213201496704,
                    beta11=8.606753230877136, beta22=0.1979064510589275, mu=1.0, lam1=8.619494661345971,
                    lam2=8.356253453307293),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=62.27746564496108, beta12=2.522898242441527,
                    beta11=2.5794567892207447, beta22=0.3365153446949378, mu=1.0, lam1=7.004057266206321,
                    lam2=8.946458021625531),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=35.05500594723491, beta12=0.4134252586704362,
                    beta11=6.362202254674538, beta22=0.18599609084582389, mu=1.0, lam1=4.703538926662721,
                    lam2=7.709784272877263),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=33.213358452493914, beta12=4.848697791244646,
                    beta11=6.23172963714539, beta22=0.17548889929648678, mu=1.0, lam1=8.022657850475856,
                    lam2=9.015355801145432),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=5.246226577638975, beta12=2.253517490858218,
                    beta11=6.278754530090792, beta22=0.25166772418453576, mu=1.0, lam1=5.93869296468322,
                    lam2=5.736254368935895),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=80.65198591198846, beta12=0.39338516207021423,
                    beta11=3.6630670980965507, beta22=0.3095846702554291, mu=1.0, lam1=6.692801168628571,
                    lam2=6.312204185184262),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=85.98777687658493, beta12=0.9711796074533023,
                    beta11=2.3694648930490274, beta22=2.5530510470232786, mu=1.0, lam1=9.661466832330653,
                    lam2=2.2835691922234727),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=4.150038599144413, beta12=0.22789245491882804,
                    beta11=0.8749862784128934, beta22=0.23889248315683864, mu=1.0, lam1=9.241534222138643,
                    lam2=8.524238173996618),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=46.25830874214237, beta12=0.4147151527673154,
                    beta11=3.1786613648104627, beta22=0.3983128862291082, mu=1.0, lam1=9.707895285203488,
                    lam2=6.212356385209284),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=15.621115694379302, beta12=0.7483215858405251,
                    beta11=8.519094999444007, beta22=1.7122598588899522, mu=1.0, lam1=2.831792495311502,
                    lam2=7.461687902653678),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=72.6919705734014, beta12=8.732357106620148,
                    beta11=8.818790214902606, beta22=0.6653203308809658, mu=1.0, lam1=7.246992762299866,
                    lam2=6.346361335756704),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=68.46843872512652, beta12=0.8270681188672625,
                    beta11=6.736658734637264, beta22=0.12661348922712107, mu=1.0, lam1=3.4577490711225805,
                    lam2=6.828095833584007),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=87.46465624070555, beta12=9.395710757057513,
                    beta11=7.108370578738668, beta22=0.4798719473380825, mu=1.0, lam1=6.913040188456229,
                    lam2=3.1120058479467962),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=17.58635068954652, beta12=0.7032038514233226,
                    beta11=2.981184453540345, beta22=0.12384003122704648, mu=1.0, lam1=5.252745684733924,
                    lam2=6.449897553195785),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=33.55058559944398, beta12=8.273166258861211,
                    beta11=3.4667979692795514, beta22=0.2592925587518409, mu=1.0, lam1=4.8908373041161,
                    lam2=5.926394340634513),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=45.2014066199586, beta12=2.4952775515783223,
                    beta11=1.460425803299695, beta22=0.18909874091184373, mu=1.0, lam1=7.293909327932473,
                    lam2=3.4740706148083156),
        AdlerParams(omega=0.0, theta=0.0, alpha21=0.0, alpha12=99.15617338975007, beta12=6.233130929009778,
                    beta11=5.723605118919424, beta22=6.682691033559752, mu=1.0, lam1=9.417320055331773,
                    lam2=7.876142313768791),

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
    ]):
        # 1. Build the S-S circuit using the generalized cell strategies.
        # We must explicitly map lam1 and lam2 since the second cell grows slower.
        cell1 = Stable(lam=params.lam1)
        cell2 = Stable(lam=params.lam2, carrying=np.inf)
        circuit = SSCircuit(cell1, cell2, params)
        x1_range = (-0.02, 2)
        x2_range = (-0.02, 4)
        params_dict = params.to_dict()
        a12 = round(params_dict['alpha12'], 2)
        b22 = round(params_dict['beta22'], 2)
        lam2 = round(params_dict['lam2'], 2)
        denom = round(a12 - b22 * lam2, 2)
        title = (f"{topology_name}\n a12={a12} b22={b22} lam2={lam2} "
                 f"denominator = {denom}")
        ax = plot_phase_diagram(circuit, title=title, x1_range=x1_range, x2_range=x2_range)
        plot_nullclines(
            ax,
            circuit,
            x1_range=x1_range,
            x2_range=x2_range,
        )
        path = save(ax.figure, f"adler_fig1e_phase_ss_specific_chosen_alpha_{i}")
        print(f"Saved: {path}")

if __name__ == "__main__":
    main()
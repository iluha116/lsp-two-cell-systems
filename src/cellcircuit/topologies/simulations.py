from analysis.stability import ON_AND_ON_OFF, ON, UNSTABLE, ON_OFF


def get_simulation_regime(result):
    if result["on_and_on_off_hits"]> 0:
        return ON_AND_ON_OFF
    elif result["on_off_hits"] > 0:
        return ON_OFF
    # elif result["on_hits"] > 0:
    #     return ON
    else:
        return UNSTABLE

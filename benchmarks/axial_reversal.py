"""A switch-time bifurcation on the symmetric three-rod continuum branch."""
import argparse
import math
import json

from .axial_branch import check
from .axial_defect import BETA, K
from .shoe_free_bath import rise_bounds


def tip_deficit(t, modes):
    """Positive Robin expansion of 320 minus detached end temperature."""
    from scipy.optimize import brentq
    terms = []
    for n in range(modes):
        root = brentq(lambda x: (n*math.pi+x)*math.sin(x)-8*math.cos(x), 0., math.pi/2)
        mu = n*math.pi+root
        sc = math.sin(root)*math.cos(root)
        terms.append(2*sc/(mu+sc)*math.exp(-mu*mu*t/40))
    partial = 20*math.fsum(terms)
    return partial, partial+20*math.exp(-(modes*math.pi)**2*t/40)


def study(delay_s=5e-5, modes=8):
    """Each gap equals the detached expansion at 6 s, defined by the series."""
    if (type(delay_s) not in (float, int) or not -6 < delay_s <= .0001
            or type(modes) is not int or modes < 2):
        raise ValueError("switch after zero and within 100 microseconds past onset, modes >= 2")
    branch = check()
    gap = [400*x for x in rise_bounds(6., modes)]
    if gap[0] < 2000 or not branch["sufficient"]:
        raise ArithmeticError("outside the checked three-rod branch")
    r = dict(delay_s=delay_s, common_gap_nm=gap, rod_count=3)
    if delay_s <= 0:
        return dict(r, event="none" if delay_s < 0 else "touch", duration_s=[0., 0.],
                    impulse_per_rod_N_s=[0., 0.])

    # In symmetry the compliance has the constant-vector eigenvalue below.
    # At load F, Hs F = 400 (mean(U) exp(beta F) - mean(U at 6)).
    compliance = 1/K+3*2.5
    slope = compliance-400*321*BETA
    cap = 1.  # bootstrap each force in newtons
    horizon = 3*delay_s
    # Bound the whole-field response using the face kernel (positive
    # cosine coefficients there). Sum all nonzero image terms geometrically.
    images = math.exp(-40/horizon)
    kernel = 2*math.sqrt(horizon/(math.pi*1e7))*(1+2*images/(1-images))
    h = 4000+100*cap
    # Compare with continued detached heating. Upper correction from
    # higher conductance and lower correction from cooling plus removing
    # the original input flux. U <= 320 by the maximum principle.
    deficit = tip_deficit(6+horizon, modes)[0]
    hot_tip_max = 320-deficit+kernel*100*cap*20
    drop = kernel*(h*(320-290*math.exp(-BETA*cap))+4000*20)
    floor = 300-drop
    tip_min = 320-tip_deficit(6., modes)[1]-drop
    scale = 400/20000
    up = [scale*4000*(320*math.exp(-BETA*cap)-hot_tip_max), scale*h*(320-tip_min)]
    down = [scale*4000*(tip_min-290), scale*h*(hot_tip_max-290*math.exp(-BETA*cap))]
    peak = [delay_s*up[0]/compliance, delay_s*up[1]/slope]
    if floor <= 290 or min(up+down) <= 0 or peak[1] >= cap:
        raise ArithmeticError("force or flux bootstrap failed")
    duration = [delay_s*(1+up[0]/down[1]), delay_s*(1+up[1]/down[0])]
    if duration[1] >= horizon:
        raise ArithmeticError("release not established within the comparison window")
    if peak[0]*duration[0]/2 == 0:
        raise ArithmeticError("impulse below numerical range")
    return dict(r, event="entry_release", duration_s=duration, peak_per_rod_N=peak,
                impulse_per_rod_N_s=[.5*p*t for p, t in zip(peak, duration)],
                heating_nm_s=up, cooling_magnitude_nm_s=down, field_floor_K=floor)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--delay-s", type=float, default=5e-5)
    parser.add_argument("--modes", type=int, default=8)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))

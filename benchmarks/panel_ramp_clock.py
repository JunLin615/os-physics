"""Generate synthetic variable windows by independent adaptive quadrature."""
import argparse
import json
import math

from scipy.integrate import quad

from .panel_variable_windows import synthetic


def average(tau, start, width, ramp, initial=0.):
    def instantaneous(t):
        if t <= 0:
            return 0.
        if t <= ramp:
            return (t+tau*math.expm1(-t/tau))/ramp
        return 1+tau/ramp*math.expm1(-ramp/tau)*math.exp(-(t-ramp)/tau)
    def with_tail(t):
        return instantaneous(t)+initial*math.exp(-max(0., t)/tau)
    if not width:
        return with_tail(start)
    return quad(with_tail, start, start+width, points=[0., ramp], epsabs=1e-16)[0]/width


def request(scale=1., rise_s=.002, preload=False, reset=False):
    record = synthetic()
    initial = [.4, .1] if preload else [0., 0.]
    def value(tau, window, c):
        (t, _), (h, _) = window
        return average(tau, t, h, .002, c)
    record["samples_K"] = [300+.75*value(.0025, w, initial[0])+.25*value(.0045, w, initial[1])
                           for w in record["windows_s"]]
    return dict(operation="cover_shift", record=record,
                options=dict(mean_s=.003*scale, spread_s=.001*scale, weight=.75,
                             initial_fractions=[0., 0.] if reset else initial,
                             shifts=[0., 0.], rates=[scale]*2, rise_s=rise_s))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scale", type=float, default=1.)
    parser.add_argument("--rise-s", type=float, default=.002)
    parser.add_argument("--preload", action="store_true")
    parser.add_argument("--reset", action="store_true")
    print(json.dumps(request(**vars(parser.parse_args())), allow_nan=False))

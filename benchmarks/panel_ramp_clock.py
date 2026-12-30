"""Generate synthetic variable windows by independent adaptive quadrature."""
import argparse
import json
import math

from scipy.integrate import quad

from .panel_variable_windows import synthetic


def average(tau, start, width, ramp):
    def instantaneous(t):
        if t <= 0:
            return 0.
        if t <= ramp:
            return (t+tau*math.expm1(-t/tau))/ramp
        return 1+tau/ramp*math.expm1(-ramp/tau)*math.exp(-(t-ramp)/tau)
    if not width:
        return instantaneous(start)
    return quad(instantaneous, start, start+width, points=[0., ramp], epsabs=1e-16)[0]/width


def request(scale=1., rise_s=.002):
    record = synthetic()
    def value(tau, window):
        (t, _), (h, _) = window
        return average(tau, t, h, .002)
    record["samples_K"] = [300+.75*value(.0025, w)+.25*value(.0045, w)
                           for w in record["windows_s"]]
    return dict(operation="cover_shift", record=record,
                options=dict(mean_s=.003*scale, spread_s=.001*scale, weight=.75,
                             shifts=[0., 0.], rates=[scale]*2, rise_s=rise_s))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scale", type=float, default=1.)
    parser.add_argument("--rise-s", type=float, default=.002)
    print(json.dumps(request(**vars(parser.parse_args())), allow_nan=False))

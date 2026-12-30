"""Bracket simultaneous free travel with nonsimultaneous Type T voltage windows."""
import argparse
import json
import math

import numpy as np
from scipy.optimize import brentq

from os_physics import solve


def _profile(x, times):
    # Synthetic detached solution in °C. No temperatures from measured records.
    temp = np.full_like(times, 320.-273.15)
    for i in range(12):
        a = i*math.pi
        z = brentq(lambda u: (a+u)*math.sin(u)-8*math.cos(u), 0., math.pi/2)
        mu = a+z
        amplitude = 40*math.sin(mu)/(mu+math.sin(mu)*math.cos(mu))
        temp -= amplitude*math.cos(mu*x)*np.exp(-mu**2*times/40)
    return temp


def sample(position, start, end, segments):
    t = np.linspace(start, end, segments+1)
    hot = _profile(position/.02, t)
    terminal = 24.+.5*(t-2.5)
    weights = 1-abs(np.linspace(-1., 1., segments+1))
    result = solve(dict(kind="type_t_window", times_s=t.tolist(), hot_C=hot.tolist(),
                        reference_C=terminal.tolist(), weights=weights.tolist(), compensation_C=25.))
    return dict(interval_s=[start, end], indicated_C=result["indicated_C"],
                terminal_C=[float(terminal.min()), float(terminal.max())])


def profile_request(probes, time_s, error_K, terminal_error_K):
    """Only the support order, measured code interval and terminal bounds are used."""
    if not all(0 <= x < math.inf for x in (error_K, terminal_error_K)):
        raise ValueError("nonnegative finite errors required")
    temperatures = []
    for probe in probes:
        earlier, later = probe["windows"]
        if not earlier["interval_s"][1] <= time_s <= later["interval_s"][0]:
            raise ValueError("windows must bracket the target time without straddling")
        corners = []
        for i, row in enumerate((earlier, later)):
            sign = 2*i-1
            ref = row["terminal_C"][i]+sign*terminal_error_K
            reading = row["indicated_C"]+sign*error_K
            hot = solve(dict(kind="type_t", indicated_C=reading, compensation_C=25.,
                             reference_C=ref))["hot_C"]
            corners.append(hot+273.15)
        temperatures.append(corners)
    return dict(kind="axial_profile", source="Synthetic windows on a detached convex heating trajectory",
                position_m=[p["position_m"] for p in probes], temperature_K=temperatures,
                initial_K=300., alpha_per_K=2e-5, gap_m=2e-6)


def study(divisions=2, width=.1, error_K=.005, terminal_error_K=.05, segments=8):
    if (type(divisions) is not int or divisions < 1 or not 0 < width <= 1.
            or type(segments) is not int or segments < 2 or segments % 2):
        raise ValueError("check intervals, width and even segment count")
    probes = [dict(position_m=float(x), windows=[sample(x, a, b, segments)
                   for a, b in ((2.5-width, 2.5), (2.5, 2.5+width))])
              for x in np.linspace(0., .02, divisions+1)]
    request = profile_request(probes, 2.5, error_K, terminal_error_K)
    return dict(probes=probes, request=request, bounds=solve(request))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--divisions", type=int, default=2)
    p.add_argument("--width", type=float, default=.1)
    p.add_argument("--segments", type=int, default=8)
    p.add_argument("--error-K", type=float, default=.005)
    p.add_argument("--terminal-error-K", type=float, default=.05)
    p.add_argument("--emit", action="store_true")
    args = vars(p.parse_args())
    emit = args.pop("emit")
    result = study(**args)
    print(json.dumps(result["request"] if emit else result, allow_nan=False))

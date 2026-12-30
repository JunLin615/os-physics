"""Cross heater preparation, sensible capacity and mesh for timed cold/warm holds."""
import argparse
import json

import numpy as np

from .shoe_face_rates import integrate
from .shoe_heater import load
from .shoe_reach import pulse_times
from .shoe_schedule import _run, _contrasts
from .shoe_tree import FAILURES


def cycles(initial_K, hold_s, warm_K, delays_s, widths_delta_s, *, divisions,
           fraction, volumetric_J_m3K, method, rtol):
    """Compare the same prepared field and material on two pulse schedules."""
    zero = [0.]*len(delays_s)
    rows = []
    for delays, widths in ((zero, zero), (delays_s, widths_delta_s)):
        times = pulse_times(hold_s, delays, widths)
        row = _run(initial_K, times, hold_s/8, method, rtol, divisions, fraction,
                   warm_K=warm_K, volumetric_J_m3K=volumetric_J_m3K,
                   delays_s=delays, widths_delta_s=widths)
        excess = [max(initial_K)-320]+[max(h["end_K"])-320 for h in row["holds"]]
        row.update(peak_excess_K=excess, edge_returns=[
            j for j in range(len(delays)) if 2*j+2 < len(excess)
            and excess[2*j] > 1e-7 and excess[2*j+1] < -1e-7 and excess[2*j+2] > 1e-7])
        rows.append(row)
    return _contrasts(rows)


def compare(divisions=3, fractions=(0., .5, 1.), capacities=(1e6,),
            power_W=2.5, duration_s=5., hold_s=.00125, warm_K=325.,
            delays_s=(.00015, -.00015), widths_delta_s=(-.00004, .00004),
            method="DOP853", rtol=1e-9):
    if method not in ("DOP853", "Radau"):
        raise ValueError("unsupported dense output")
    pulse_times(hold_s, delays_s, widths_delta_s)
    source = load(divisions, power_W)
    rows = []
    for capacity in capacities:
        for fraction in fractions:
            settings = dict(divisions=divisions, fraction=fraction, volumetric_J_m3K=capacity,
                            method=method, rtol=rtol)
            row = dict(**settings)
            rows.append(row)
            try:
                prep = integrate(np.full(len(source), 300.), rtol, heater_W=source,
                                 divisions=divisions, consistent_fraction=fraction,
                                 volumetric_J_m3K=capacity, method=method, baths_K=(320.,),
                                 hold_s=duration_s)[0]
                row.update(preparation=prep, heater_J=float(source.sum()*duration_s))
                row["runs"] = cycles(prep["end_K"], hold_s, warm_K, delays_s,
                                     widths_delta_s, **settings)
            except FAILURES as exc:
                row["unresolved"] = str(exc)
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--divisions", type=int, default=3)
    p.add_argument("--duration-s", type=float, default=5.)
    p.add_argument("--power-W", type=float, default=2.5)
    p.add_argument("--hold-s", type=float, default=.00125)
    p.add_argument("--warm-K", type=float, default=325.)
    p.add_argument("--fractions", type=float, nargs="+", default=[0., .5, 1.])
    p.add_argument("--capacities", type=float, nargs="+", default=[1e6])
    p.add_argument("--delays-s", nargs="+", type=float, default=[.00015, -.00015])
    p.add_argument("--widths-delta-s", nargs="+", type=float, default=[-.00004, .00004])
    p.add_argument("--method", choices=["DOP853", "Radau"], default="DOP853")
    p.add_argument("--rtol", type=float, default=1e-9)
    args = p.parse_args()
    print(json.dumps(dict(settings=vars(args), rows=compare(**vars(args))), allow_nan=False))

"""Synthetic compliance check against incremental return mapping and heat balance."""
import argparse
import json

import numpy as np

from sliding_heat import case
from os_physics import solve


def driven(n):
    return dict(case(n, 0), drive_N_m=[1000, 2000])


def increments(data):
    # Freeze pairing over a small step. Use the series stiffness on the
    # command increment relative to the currently interpolated track motion.
    d, b = np.array(data["a_m"]), np.array(data["b_m"])
    k = np.array(data["stiffness_N_m"])
    drive = np.array(data["drive_N_m"])
    series = 1/(1/k+1/drive)
    limit = data["friction"]*np.array(data["normal_N"])
    force = np.zeros_like(limit)
    for i, dt in enumerate(np.diff(data["times_s"])):
        actual = d[i]-force/drive
        relative = d[i+1]-d[i]-np.interp(actual, b[i], b[i+1]-b[i])
        trial = force+series*relative
        force = np.clip(trial, -limit, limit)
        loss = limit*abs(trial-force)/series
        yield dt, actual, b[i], loss


def reference(n):
    heat = 0.
    rise = np.zeros(6)
    readings = []
    for i, (dt, actual, track, loss) in enumerate(increments(driven(n))):
        heat += loss.sum()
        # Forward Euler conduction on the two insulated chains in sliding_heat.
        exchange = np.diff(rise)*[.02, 0, .01, .01, .01]*dt
        rise[:-1] += exchange/.01
        rise[1:] -= exchange/.01
        rise[:2] += .3*loss/.01
        for x, energy in zip(actual, loss):
            j = np.searchsorted(track, x)-1
            f = (x-track[j])/(track[j+1]-track[j])
            rise[j+2] += .7*energy*(1-f)/.01
            rise[j+3] += .7*energy*f/.01
        if i+1 in (n, 2*n):
            readings.append(rise.copy())
    return heat, np.array(readings)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    if parser.parse_args().emit:
        print(json.dumps(driven(32)))
    else:
        n = 128
        r = solve(driven(n))
        heat = sum(x["dissipated_J"] for x in r["history"])
        rise = np.array(r["thermal"]["history_K"])[[n, 2*n]]-300
        print("heat_mJ, outer_B_at_turn_mK", heat*1e3, rise[0, -1]*1e3)
        print("reference_steps_per_leg  heat_difference_uJ  max_temperature_difference_uK")
        for steps in (256, 1024, 4096, 16384):
            loss, temp = reference(steps)
            print(steps, (loss-heat)*1e6, abs(temp-rise).max()*1e6)

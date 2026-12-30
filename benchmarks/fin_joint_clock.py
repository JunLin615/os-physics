"""Share clock and drift timing across two synthetic loaded-fin runs."""
from itertools import product
import json
from pathlib import Path

import numpy as np

from benchmarks.fin_drift import network
from benchmarks.fin_ramps import integrate
from benchmarks.fin_switch import fit
from os_physics import solve
from os_physics.fin_switch import ramp_response


def channel(run, index, span, delay_s, ppm, shift_s):
    key = "span" if span else "bead"
    rate = 1. if span else 1.+ppm*1e-6
    delay = 0. if span else delay_s
    windows = [(a*rate-delay, b*rate-delay) for a, b, *_ in run[key]]
    centres = [sum(run["span"][k][:2])/2 for k in (0, 2)]
    knots = [t+offset+shift_s for t in centres for offset in (-2., 2.)]
    d = .75*(index+1)/2
    settings = [(1.02+.04*u, 1.2+.6*u) if span else (1., .3-.2*u)
                for u in (0., d, d, -d)]
    return windows, knots, settings


def target(run, index, ports, delay_s, ppm):
    return np.concatenate([
        integrate(run["frequency_Hz"], *channel(run, index, j, delay_s, ppm, 0.),
                  .0005*ports[j]) for j in (1, 0)])


def compare(n=4800, m=800, clocks=((.12, 20), (.12, 20)), *,
            shifts_s=(-.5, 0., .5), delays_s=(.10, .11, .12, .13, .14),
            rates_ppm=(0, 10, 20, 30, 40)):
    """Grid witnesses with run-specific nuisance parameters, times in seconds."""
    model = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
    rod = model["loaded_cover"]["rod"]
    runs = model["runs"]
    frequencies = [run["frequency_Hz"] for run in runs]
    response = solve(dict(rod, kind="fin_impedance", frequency_Hz=frequencies))
    ports = (np.array(response["real_K_W"])+1j*np.array(response["imag_K_W"]))[:, 2:, 0]
    cells = [network(rod, f, n, m) for f in frequencies]
    data = [target(run, i, ports[i], *clock)
            for i, (run, clock) in enumerate(zip(runs, clocks, strict=True))]
    masks = [np.r_[np.ones(len(run["span"])), np.zeros(len(run["bead"]))] for run in runs]
    grid = []
    candidates = list(product(shifts_s, delays_s, rates_ppm))
    if not candidates:
        raise ValueError("empty joint clock grid")
    for shift, delay, ppm in candidates:
        fits = []
        for i, run in enumerate(runs):
            z = np.concatenate([
                cells[i][j]*np.array(ramp_response(frequencies[i],
                    *channel(run, i, j, delay, ppm, shift), 512)) for j in (1, 0)])
            fits.append(fit(z, data[i], masks[i]))
        grid.append(dict(delay_s=delay, rate_ppm=ppm, shift_s=shift, runs=fits,
                         joint_max_uK=max(r["fitted_max_uK"] for r in fits)))
    return dict(rod_cells=n, lead_cells=m, frequency_Hz=frequencies, input_delay_s_ppm=clocks,
                target_ac_K=[row.tolist() for row in data], grid=grid,
                joint_best=min(range(len(grid)), key=lambda k: grid[k]["joint_max_uK"]),
                separate_best=[min(range(len(grid)), key=lambda k: grid[k]["runs"][i]["fitted_max_uK"])
                               for i in range(len(runs))],
                joint_within_1uK=[k for k, r in enumerate(grid) if r["joint_max_uK"] <= 1.])


if __name__ == "__main__":
    print(json.dumps([compare(n, m, clocks) for n, m in ((1200, 200), (4800, 800))
                      for clocks in (((.12, 20), (.12, 20)), ((.11, 0), (.13, 40)))],
                     allow_nan=False))

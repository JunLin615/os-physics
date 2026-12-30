"""Joint error ranges for a depth-weighted strip across heater switch-off."""
import argparse
import json

import numpy as np

from benchmarks.panel_layer_strip import _project, model, solve


def _gain(rate):
    """Window mean for a 100 ms pulse, 10 ms lag and [90,110] ms window."""
    b = 100.
    if np.any(abs(rate-b) < 1e-5):
        raise ValueError("unresolved poles in the independent strip reference")

    def primitive(t):
        return t+(b*np.expm1(-rate*t)/rate-rate*np.expm1(-b*t)/b)/(b-rate)
    return (primitive(.11)-primitive(.09)-primitive(.01))/.02


def pulse(nx, ny, denominator, steps, modes=None):
    if denominator < 1 or nx % denominator or steps < 1:
        raise ValueError("align the source layer and use positive step counts")
    data = model(nx, ny, 1 if modes is None else modes, nx//denominator)
    grid = data["grid"]
    power = np.array(grid.pop("generation_W_m3"))*np.prod(grid["spacing_m"])
    data.update(times_s=np.linspace(0., .2, 2*steps+1).tolist(),
                extra_power_W=[power.tolist()]*steps+[(0*power).tolist()]*steps)
    boxes = data["grid_probes"]
    strip = boxes["strip"]
    if modes is None:
        del strip["modes_xyz"]
    strip.update(grid_modal=True, lag_s=.01, initial_indicated_K=300.001, windows_s=[[.09, .11]])
    boxes["half"] = dict(strip, low_m=[.01*(1-.5/denominator), .0055, 0.])
    return data


def compare(nx=128, ny=20, denominator=64, steps=4, modes=384, outer=(.5, .75)):
    if not 0 <= outer[0] <= outer[1] <= 1:
        raise ValueError("require an ordered outer weight range in [0,1]")
    # The continuous-time grid and staircase solutions need only the switch.
    reference = solve(pulse(nx, ny, denominator, 1, modes))["grid_probes"]
    samples = reference if steps == 1 else solve(pulse(nx, ny, denominator, steps))["grid_probes"]
    memory = .001*(np.exp(-9)-np.exp(-11))/2
    boxes = []
    for name, scale in (("strip", 1.), ("half", .5)):
        smooth = _project(1/denominator, scale/denominator, 4096, 256, lambda lam: _gain(.1*lam))
        row = reference[name]
        stair = row["series"]["windows"][0]
        grid = row["grid_modal"]["windows"][0]["mean_rise_K"]
        interp = samples[name]["windows"][0]["mean_K"]-300.
        boxes.append([smooth["rise_K"]+memory, stair["mean_rise_K"], grid, interp,
                      smooth["radius_K"], stair["radius_K"]])
    endpoints = []
    for w in outer:
        weights = np.array([2*(1-w), 2*w-1])
        smooth, stair, grid, interp = weights @ np.array(boxes)[:, :4]
        rs, rt = abs(weights) @ np.array(boxes)[:, 4:]
        endpoints.append(dict(outer=w, smooth_K=smooth, staircase_K=stair,
                              grid_modal_K=grid, interpolated_K=interp,
                              smooth_radius_K=rs, staircase_radius_K=rt,
                              errors_uK=dict(load=[1e6*(stair-smooth), 1e6*(rs+rt)],
                                             grid=[1e6*(grid-stair), 1e6*rt],
                                             sampling=[1e6*(interp-grid), 0.],
                                             spatial=[1e6*(grid-smooth), 1e6*rs],
                                             total=[1e6*(interp-smooth), 1e6*rs])))
    ranges = {}
    for key in endpoints[0]["errors_uK"]:
        ends = [e["errors_uK"][key] for e in endpoints]
        ranges[key] = [min(v-r for v, r in ends), max(v+r for v, r in ends)]
    return dict(nx=nx, ny=ny, steps=steps, modes=modes, depth_m=.01/denominator,
                endpoints=endpoints, ranges_uK=ranges)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--nx", type=int, default=128)
    p.add_argument("--ny", type=int, default=20)
    p.add_argument("--denominator", type=int, default=64)
    p.add_argument("--steps", type=int, default=4)
    p.add_argument("--modes", type=int, default=384)
    p.add_argument("--outer", type=float, nargs=2, default=[.5, .75])
    p.add_argument("--emit", action="store_true")
    a = p.parse_args()
    args = a.nx, a.ny, a.denominator, a.steps
    data = pulse(*args) if a.emit else compare(*args, a.modes, a.outer)
    print(json.dumps(data, allow_nan=False))

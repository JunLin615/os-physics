"""Replay material damping deposits on an independent thermal circuit."""
from math import fsum

import numpy as np

from .lens_cooling import thermal_loop


def solve(case, history, *, circuit, body_nodes):
    """Average accepted pulse energy over circuit load windows, in the pulse frame."""
    frame = case["structure"]["frame"]
    bodies = case["metadata"]["bodies"]
    net = circuit["network"]
    count = len(net["initial_K"])
    offset = circuit["auxiliary_offset"]
    if (circuit["frame"] != frame or not isinstance(body_nodes, dict)
            or set(body_nodes) != set(bodies) or type(offset) is not int
            or not 0 <= offset < count
            or any(type(i) is not int or not 0 <= i < offset for i in body_nodes.values())):
        raise ValueError("match circuit frame and map each body to a solid node")
    times = np.asarray(net["times_s"], float)
    clock = np.asarray([r["time_s"] for r in history], float)
    if (times.ndim != 1 or len(times) < 2 or not np.isfinite(times).all()
            or times[0] != 0 or np.any(np.diff(times) <= 0)
            or len(clock) < 2 or not np.isfinite(clock).all() or np.any(np.diff(clock) <= 0)
            or clock[0] < 0 or clock[-1] > times[-1]):
        raise ValueError("circuit times_s must span the accepted pulse segment")
    shape = (len(times)-1, count)
    extra = np.asarray(net.get("extra_power_W", np.zeros(shape)), float)
    if extra.shape != shape:
        raise ValueError("give extra_power_W per load interval and node")
    energy = np.zeros(shape)
    totals = dict.fromkeys(bodies, 0.)
    n = len(case["structure"]["nodes_m"])
    j = 0
    for start, end, sample in zip(clock, clock[1:], history[1:]):
        heat = sample.get("heat", {})
        deposits = [np.asarray(heat[key], float) for key in ("damping_nodal_J", "dashpot_nodal_J")
                    if key in heat]
        if not deposits or any(d.shape != (n,) or not np.isfinite(d).all() or
                               np.any(d < 0) for d in deposits):
            raise ValueError("require nonnegative nodal damping or dashpot deposits at every step")
        nodal = sum(deposits)
        received = np.zeros(count)
        for name, body in bodies.items():
            k = body["node_offset"]
            value = fsum(nodal[k:k+len(body["node_tags"])])
            received[body_nodes[name]] += value
            totals[name] += value
        while times[j+1] <= start:
            j += 1
        while True:
            overlap = min(end, times[j+1])-max(start, times[j])
            energy[j] += received*(overlap/(end-start))
            if end <= times[j+1]:
                break
            j += 1
    power = energy/np.diff(times)[:, None]
    inputs = dict(circuit, network=dict(net, extra_power_W=(extra+power).tolist()))
    return dict(body_J=totals, body_nodes=body_nodes, deposited_J=energy.tolist(),
                transfer_error_J=fsum(energy.flat)-fsum(totals.values()),
                inputs=inputs, result=thermal_loop(**inputs))

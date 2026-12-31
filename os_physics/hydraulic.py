"""Pressure-driven linear resistors feeding the wall coolant solver."""
from copy import deepcopy

import numpy as np
from scipy.sparse.csgraph import connected_components

from ._wall_coolant import _schedule


def solve(ports, branches, heat_capacity_J_m3K, intervals=None):
    """Return pressure, signed volume flow and implicit wall coolant inputs.

    Each fixed pressure port is a reservoir. Each other node is a
    storage-free mixing junction. A positive flow goes from a to b.
    """
    if intervals is not None and (type(intervals) is not int or intervals <= 0):
        raise ValueError("give a positive transient interval count")
    if not ports or not branches:
        raise ValueError("give pressure ports and coolant branches")
    cv = _schedule(heat_capacity_J_m3K, None, "heat_capacity_J_m3K")[0]
    nodes = dict.fromkeys(ports)
    n = intervals or 1
    fixed = np.empty((len(ports), n))
    temperatures = {}
    for j, (name, port) in enumerate(ports.items()):
        if set(port) != {"pressure_Pa", "temperature_K"}:
            raise ValueError("give reservoir pressure_Pa and temperature_K")
        p = port["pressure_Pa"]
        values = p if isinstance(p, list) else [p]*n
        if (isinstance(p, list) and intervals is None or len(values) != n
                or any(type(v) not in (float, int) or not np.isfinite(v) for v in values)):
            raise ValueError("give finite gauge pressure_Pa constant or per interval")
        fixed[j] = values
        temperatures[name] = _schedule(port["temperature_K"], intervals, "temperature_K")

    resistance = []
    for branch in branches:
        if (set(branch) != {"a", "b", "resistance_Pa_s_m3", "segments"}
                or branch["a"] == branch["b"] or not branch["segments"]):
            raise ValueError("give distinct a and b, resistance_Pa_s_m3 and wall segments")
        nodes[branch["a"]] = nodes[branch["b"]] = None
        resistance.append(_schedule(branch["resistance_Pa_s_m3"], None, "resistance_Pa_s_m3")[0])
    if not all(isinstance(k, str) and k for k in nodes):
        raise ValueError("give nonempty node names")
    index = {name: i for i, name in enumerate(nodes)}
    incidence = np.zeros((len(nodes), len(branches)))
    for i, branch in enumerate(branches):
        incidence[index[branch["a"]], i] = 1.
        incidence[index[branch["b"]], i] = -1.
    # Reference each component to one of its ports for exact isobaric stops.
    laplace = (incidence/resistance) @ incidence.T
    k = len(ports)
    _, labels = connected_components(laplace != 0, directed=False)
    refs = {label: j for j, label in enumerate(labels[:k])}
    if set(labels)-refs.keys():
        raise ValueError("connect each hydraulic component to a pressure port")
    datum = fixed[[refs[label] for label in labels]]
    relative = fixed-datum[:k]
    try:
        free = np.linalg.solve(laplace[k:, k:], -laplace[k:, :k] @ relative)
    except np.linalg.LinAlgError as exc:
        raise ValueError("connect each hydraulic component to a pressure port") from exc
    pressure = np.vstack((relative, free))
    flow = (incidence.T @ pressure)/np.asarray(resistance)[:, None]

    def pack(values):
        return values if intervals is not None else values[0]

    streams = []
    for branch, q in zip(branches, flow):
        a, b = branch["a"], branch["b"]
        # Internal mixing replaces the fallback temperature for nonzero flow.
        inlet = [temperatures.get(b if v < 0 else a, next(iter(temperatures.values())))[j]
                 for j, v in enumerate(q)]
        streams.append(dict(segments=deepcopy(branch["segments"]),
                            junctions=[None if name in ports else name for name in (a, b)],
                            inlet_K=pack(inlet), reverse=pack((q < 0).tolist()),
                            capacity_rate_W_K=pack((cv*abs(q)).tolist())))
    return dict(pressure_Pa={name: pack(p.tolist()) for name, p in zip(nodes, pressure+datum)},
                flow_m3_s=[pack(q.tolist()) for q in flow],
                net_supply_m3_s={name: pack(q.tolist()) for name, q in zip(ports, incidence[:k] @ flow)},
                coolant_streams=streams)

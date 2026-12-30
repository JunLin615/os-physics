"""One-way warm-up study of a fixed +x beam on a planar instrument."""

import numpy as np
from . import frame, thermal


def locate(nodes_m, point_m, tolerance_m):
    """Reject detached and ambiguous anchors after geometry regeneration."""
    nodes = np.asarray(nodes_m, float)
    target = np.asarray(point_m, float)
    if nodes.ndim != 2 or target.shape != (nodes.shape[1],) or tolerance_m < 0:
        raise ValueError("check coordinate dimensions and nonnegative tolerance_m")
    distance = np.linalg.norm(nodes - target, axis=1)
    hits = np.flatnonzero(distance <= tolerance_m)
    if len(hits) != 1:
        raise ValueError(f"anchor {point_m} matches {len(hits)} nodes, check geometry")
    return int(hits[0])


def solve(network, structure, sections, reference_K, near_m, far_m, datum_m,
          tolerance_m, bench_frame, settling_limit_rad=None, settling_resolution_s=None,
          detector_windows=None):
    """Thermal section pairs ordered from negative to positive local y."""
    if not bench_frame or reference_K <= 0 or len(sections) != len(structure["elements"]):
        raise ValueError("provide a bench frame, positive reference K and one section per element")
    xy = np.asarray(structure["nodes_m"], float)
    near, far, datum = [locate(xy, p, tolerance_m) for p in (near_m, far_m, datum_m)]
    baseline, offset = xy[far] - xy[near]
    if baseline <= 0 or abs(offset) > tolerance_m:
        raise ValueError("far detector must lie along +x from near detector")
    heat = thermal.solve(**network)

    def response(T):
        members = []
        for member, (low, high, depth) in zip(structure["elements"], sections):
            if depth <= 0 or any(type(i) is not int or not 0 <= i < len(T) for i in (low, high)):
                raise ValueError("section requires two valid thermal nodes and positive depth in m")
            if {"delta_K", "gradient_K_m"} & member.keys() or "alpha_per_K" not in member:
                raise ValueError("specify alpha_per_K and let sections supply all temperatures")
            members.append(dict(member, delta_K=(T[high]+T[low])/2-reference_K,
                                gradient_K_m=(T[high]-T[low])/depth))
        result = frame.solve(**dict(structure, elements=members))
        u = np.asarray(result["displacement_m_rad"])
        dy = u[far, 1] - u[near, 1]
        return dict(relative_y_m=dy, datum_rad=u[datum, 2], pointing_rad=-dy/baseline,
                    internal_y_m=dy-baseline*u[datum, 2], structure=result)

    history = [response(t) for t in heat.get("history_K", [heat["temperature_K"]])]
    report = dict(bench_frame=bench_frame, thermal=heat, history=history,
                  pointing_rad=history[-1]["pointing_rad"])
    if settling_limit_rad is not None:
        if network.get("extra_power_W") is not None:
            raise ValueError("settling requires constant input power, omit settling_limit_rad for pulses")
        if settling_limit_rad < 0 or "times_s" not in heat:
            raise ValueError("settling requires transient times and nonnegative tolerance")
        steady = thermal.solve(**{k: v for k, v in network.items()
                                  if k not in ("times_s", "initial_K", "capacity_J_K", "integrator")})
        target = response(steady["temperature_K"])["pointing_rad"]
        last = max((i for i, v in enumerate(history)
                    if abs(v["pointing_rad"] - target) > settling_limit_rad), default=-1)
        report.update(steady_rad=target, settled_sample_s=(
            heat["times_s"][last+1] if last+1 < len(history) else None))
    if detector_windows is not None and settling_resolution_s is None:
        raise ValueError("detector_windows requires continuous settling")
    if settling_resolution_s is not None:
        from ._monitor_settle import continuous

        if settling_limit_rad is None:
            raise ValueError("give settling_limit_rad for continuous settling")
        report["continuous"] = continuous(network, steady["temperature_K"], response,
                                          settling_limit_rad, settling_resolution_s,
                                          detector_windows, (near, baseline))
    return report

"""Bracket support-load crossings under piecewise-linear thermal histories."""
from math import fsum

import numpy as np


def _peak(left, middle, right):
    """Largest sampled free overtravel over quadratic time on [0,1]."""
    best = max((float(x), t, i) for t, row in ((0., left), (1., right))
               for i, x in enumerate(row))
    for i, (a, b, c) in enumerate(zip(left, middle, right)):
        quadratic = 2*((a-b)+(c-b))
        linear = c-a-quadratic
        if quadratic < 0 and 0 < linear < -2*quadratic:
            t = float(-linear/(2*quadratic))
            best = max(best, (float(a+t*linear/2), t, i))
    return dict(excess_m=best[0], fraction=best[1], sample=best[2])


def _stop_projection(structure, stop, detached):
    from ._stops import _samples

    if (len(structure["stops"]) != 1 or "gap_m" not in stop or "clip_P1" in stop
            or any("stiffness_law" in m for m in structure["materials"])):
        raise ValueError("free_peak requires a single sampled unilateral stop and fixed stiffness")
    matrix = None

    def projection(temperature):
        nonlocal matrix
        state = detached(temperature)
        displacement = np.asarray(state["displacement_m"]+state.get("mid_displacement_m", [])).ravel()
        if matrix is None:
            matrix = _samples([stop], np.asarray(structure["nodes_m"]), structure["tetrahedra"],
                              state.get("mid_edges"), len(displacement))[0]
        return matrix @ displacement-stop["gap_m"]

    return projection


def locate(requests, structure, times, temperatures, snapshots, resolve, detached=None):
    if times is None or not isinstance(requests,dict) or not requests:
        raise ValueError("stop_crossings requires a transient and named requests")
    stops = structure.get("stops",[])
    samples = {row["index"]:row["structure"]["stop_resultants"] for row in snapshots
               if "stop_resultants" in row["structure"]}
    output = {}
    for label,spec in requests.items():
        if (not isinstance(label,str) or not label or not isinstance(spec,dict)
                or set(spec)-{"substeps", "free_peak", "window_panels", "window_cut_s", "coupled_panels"}!={"stop","compression_N","tolerance_s"}):
            raise ValueError("give stop, compression_N and tolerance_s per stop_crossings request")
        index,limit,tol = spec["stop"],spec["compression_N"],spec["tolerance_s"]
        if (type(index) is not int or not 0<=index<len(stops)
                or any(type(v) not in (float,int) or not 0<v<np.inf for v in (limit,tol))):
            raise ValueError("check stop index, positive compression_N and positive tolerance_s")
        count = spec.get("substeps", 1)
        if type(count) is not int or count < 1:
            raise ValueError("substeps must be a positive integer")
        if type(spec.get("free_peak", False)) is not bool:
            raise ValueError("free_peak must be boolean")
        panels = spec.get("window_panels")
        if "window_panels" in spec and (type(panels) is not int or panels < 1
                                        or not spec.get("free_peak")):
            raise ValueError("window_panels requires a positive integer and free_peak")
        cut = spec.get("window_cut_s")
        if "window_cut_s" in spec and (not panels or type(cut) not in (int, float)
                                        or not 0 < cut < np.inf):
            raise ValueError("positive window_cut_s requires window_panels")
        coupled = spec.get("coupled_panels")
        if "coupled_panels" in spec and (not panels or type(coupled) is not int or coupled < 1):
            raise ValueError("positive integer coupled_panels requires window_panels")
        probe = None
        if spec.get("free_peak"):
            if detached is None:
                raise ValueError("missing detached mechanics")
            probe = _stop_projection(structure, stops[index], detached)
            left = probe(np.asarray(temperatures[0]))

        def compression(resultants):
            return -resultants[index]["normal_force_N"]
        for i,temp in enumerate(temperatures):
            if i not in samples:
                samples[i] = resolve(np.asarray(temp))["stop_resultants"]
        forces = [compression(samples[i]) for i in range(len(times))]
        crossings = []
        intervals = []
        for i, (first, last) in enumerate(zip(forces, forces[1:])):
            start, end = map(float, times[i:i+2])

            def interpolate(time):
                fraction = (time-start)/(end-start)
                return (1-fraction)*np.asarray(temperatures[i])+fraction*np.asarray(temperatures[i+1])

            def evaluate(time):
                return compression(resolve(interpolate(time))["stop_resultants"])

            grid = [start]+[start+(end-start)*(j/count) for j in range(1, count)]+[end]
            if any(a >= b for a, b in zip(grid, grid[1:])):
                raise ValueError("stop substeps below time resolution")
            peak = {}
            if probe is not None:
                right = probe(np.asarray(temperatures[i+1]))
                mid = probe((np.asarray(temperatures[i])+np.asarray(temperatures[i+1]))/2)
                peak = _peak(left, mid, right)
                if panels:
                    from ._pressure_windows import integrate, windows
                    from fractions import Fraction
                    minimum = None if cut is None else Fraction(cut)/(Fraction(end)-Fraction(start))
                    individual = [] if coupled else None
                    ranges = windows(left, mid, right, min_fraction=minimum, sample_runs=individual)
                    if coupled:
                        from ._pressure_windows import compare_events, coupled_windows
                        projection = _stop_projection(structure, stops[index], resolve)
                        pieces, events = coupled_windows(
                            ranges, start, end, lambda t: projection(interpolate(t)), coupled, tol)
                        refined = integrate(pieces, start, end, evaluate, panels)
                    runs = integrate(ranges, start, end, evaluate, panels)
                left = right
                time = end if peak["fraction"] == 1 else start+(end-start)*peak["fraction"]
                if 0 < peak["fraction"] < 1:
                    if not start < time < end:
                        raise ValueError("free peak below time resolution")
                    if time not in grid:
                        grid.append(time)
                        grid.sort()
                peak["time_s"] = time
            loads = [first]+[evaluate(t) for t in grid[1:-1]]+[last]
            if "substeps" in spec or probe is not None:
                impulse = fsum((b-a)*(x+y)/2 for a, b, x, y in
                               zip(grid, grid[1:], loads, loads[1:]))
                intervals.append(dict(times_s=grid, compression_N=loads, trapezoid_N_s=impulse))
                if probe is not None:
                    intervals[-1]["detached_peak"] = peak
                    if panels:
                        intervals[-1]["candidate_windows"] = runs
                        if coupled:
                            predicted = [[[end if t == 1 else start+float(t)*(end-start) for t in run]
                                          for run in group] for group in individual]
                            intervals[-1].update(coupled_events=events, coupled_windows=refined,
                                                 detached_sample_windows_s=predicted,
                                                 event_comparisons=compare_events(
                                                     predicted, events, start, end))
            for j, (low, high) in enumerate(zip(loads, loads[1:])):
                if (low >= limit) == (high >= limit):
                    continue
                a, b = grid[j:j+2]
                linear = a+(b-a)*(limit-low)/(high-low)
                steps = 0
                while b-a > tol:
                    t = a+(b-a)/2
                    if not a < t < b:
                        raise ValueError("stop crossing tolerance below time resolution")
                    force = evaluate(t)
                    if (force >= limit) == (low >= limit):
                        a, low = t, force
                    else:
                        b, high = t, force
                    steps += 1
                row = dict(interval=i, entering=high >= limit, bracket_s=[a, b],
                           bracket_N=[low, high], linear_force_time_s=linear, steps=steps)
                if "substeps" in spec or probe is not None:
                    row["substep"] = j
                crossings.append(row)
        output[label] = dict(**spec, sample_compression_N=forces, crossings=crossings)
        if intervals:
            output[label].update(intervals=intervals,
                                 trapezoid_N_s=fsum(row["trapezoid_N_s"] for row in intervals))
            if panels:
                output[label]["gauss_N_s"] = fsum(window["gauss_N_s"] for row in intervals
                                                  for window in row["candidate_windows"])
                if coupled:
                    output[label]["coupled_gauss_N_s"] = fsum(
                        w["gauss_N_s"] for row in intervals for w in row["coupled_windows"])
    return output

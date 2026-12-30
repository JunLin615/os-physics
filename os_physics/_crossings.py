"""Bracket support-load crossings under piecewise-linear thermal histories."""
from math import fsum

import numpy as np


def locate(requests, structure, times, temperatures, snapshots, resolve):
    if times is None or not isinstance(requests,dict) or not requests:
        raise ValueError("stop_crossings requires a transient and named requests")
    stops = structure.get("stops",[])
    samples = {row["index"]:row["structure"]["stop_resultants"] for row in snapshots
               if "stop_resultants" in row["structure"]}
    output = {}
    for label,spec in requests.items():
        if (not isinstance(label,str) or not label or not isinstance(spec,dict)
                or set(spec)-{"substeps"}!={"stop","compression_N","tolerance_s"}):
            raise ValueError("give stop, compression_N and tolerance_s per stop_crossings request")
        index,limit,tol = spec["stop"],spec["compression_N"],spec["tolerance_s"]
        if (type(index) is not int or not 0<=index<len(stops)
                or any(type(v) not in (float,int) or not 0<v<np.inf for v in (limit,tol))):
            raise ValueError("check stop index, positive compression_N and positive tolerance_s")
        count = spec.get("substeps", 1)
        if type(count) is not int or count < 1:
            raise ValueError("substeps must be a positive integer")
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

            def evaluate(time):
                fraction = (time-start)/(end-start)
                temp = (1-fraction)*np.asarray(temperatures[i])+fraction*np.asarray(temperatures[i+1])
                return compression(resolve(temp)["stop_resultants"])

            grid = [start]+[start+(end-start)*(j/count) for j in range(1, count)]+[end]
            if any(a >= b for a, b in zip(grid, grid[1:])):
                raise ValueError("stop substeps below time resolution")
            loads = [first]+[evaluate(t) for t in grid[1:-1]]+[last]
            if "substeps" in spec:
                impulse = fsum((b-a)*(x+y)/2 for a, b, x, y in
                               zip(grid, grid[1:], loads, loads[1:]))
                intervals.append(dict(times_s=grid, compression_N=loads, trapezoid_N_s=impulse))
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
                if "substeps" in spec:
                    row["substep"] = j
                crossings.append(row)
        output[label] = dict(**spec, sample_compression_N=forces, crossings=crossings)
        if intervals:
            output[label].update(intervals=intervals,
                                 trapezoid_N_s=fsum(row["trapezoid_N_s"] for row in intervals))
    return output

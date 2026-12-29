"""Bracket support-load crossings under piecewise-linear thermal histories."""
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
                or set(spec)!={"stop","compression_N","tolerance_s"}):
            raise ValueError("give stop, compression_N and tolerance_s per stop_crossings request")
        index,limit,tol = spec["stop"],spec["compression_N"],spec["tolerance_s"]
        if (type(index) is not int or not 0<=index<len(stops)
                or any(type(v) not in (float,int) or not 0<v<np.inf for v in (limit,tol))):
            raise ValueError("check stop index, positive compression_N and positive tolerance_s")
        def compression(resultants):
            return -resultants[index]["normal_force_N"]
        for i,temp in enumerate(temperatures):
            if i not in samples:
                samples[i] = resolve(np.asarray(temp))["stop_resultants"]
        forces = [compression(samples[i]) for i in range(len(times))]
        crossings = []
        for i,(low,high) in enumerate(zip(forces,forces[1:])):
            if (low>=limit)==(high>=limit):
                continue
            a,b = map(float,times[i:i+2])
            start,end = a,b
            linear = a+(b-a)*(limit-low)/(high-low)
            steps = 0
            while b-a>tol:
                t = a+(b-a)/2
                if not a<t<b:
                    raise ValueError("stop crossing tolerance below time resolution")
                fraction = (t-start)/(end-start)
                temp = (1-fraction)*np.asarray(temperatures[i])+fraction*np.asarray(temperatures[i+1])
                force = compression(resolve(temp)["stop_resultants"])
                if (force>=limit)==(low>=limit):
                    a,low = t,force
                else:
                    b,high = t,force
                steps += 1
            crossings.append(dict(interval=i,entering=high>=limit,bracket_s=[a,b],
                                  bracket_N=[low,high],linear_force_time_s=linear,steps=steps))
        output[label] = dict(**spec,sample_compression_N=forces,crossings=crossings)
    return output

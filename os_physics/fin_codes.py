"""Voltage averaging and quantized contrasts of loaded Type T bead readings."""
from math import ceil, exp, floor, log1p, sqrt

from .fin_flag import solve as schedule
from .fin_gate import solve as gate
from .fin_impedance import _geometry, _impedance
from .fin_loaded import _positive
from .fin_timed import solve as timed
from .type_t import emf


def _span(start, width):
    """Maximum decay difference over all positive rates; ages in microseconds."""
    if start <= 0:
        return 1.
    return width/(start+width)*exp(-start/width*log1p(width/start))


def _codes(interval, quantum, error):
    low, high = interval
    result = [ceil((low-error)/quantum), floor((high+error)/quantum)]
    if result[0] > result[1]:
        raise ArithmeticError("unresolved code lattice at current precision")
    return result


def solve(*, timer, rod, times_us, power_W, terms, ambient_C, quantum_K,
          partitions=1, nodes=18):
    """Ideal matched compensation, average voltage then round absolute Celsius."""
    emf(ambient_C)
    q = _positive(quantum_K)
    result = timed(timer=timer,rod=rod,times_us=times_us,power_W=power_W,
                   terms=terms,partitions=partitions,nodes=nodes)
    if not result["feasible"]:
        return result
    weights = [term[-1] for term in terms]
    if any(type(w) is not int for w in weights) or sum(weights)!=0:
        raise ValueError("supply integer contrast weights summing to zero")
    nominal = dict(rod)
    ranges = nominal.pop("probe_ranges",None) or [{} for p in rod["probes"]]
    ratio = min([1.] + [lo/p[k] for p,r in zip(rod["probes"],ranges)
                        for k,(lo,_) in r.items() if k.endswith("_W_K")])
    dc = _impedance(0., *_geometry(**nominal)).real.diagonal()
    if min(dc)<=0:
        raise ArithmeticError("unresolved DC scale")
    low, high = result["outer_K"]
    traces = schedule(**timer)
    changes = list(zip(times_us,[b-a for a,b in zip([0.]+power_W,power_W+[0.])]))
    history_limit = max(power_W+[0.])-min(power_W+[0.])
    bias = []
    for i,j,offset,width,w in terms:
        scale = sqrt(dc[0]*dc[j+2])/ratio
        emf(ambient_C+min(power_W+[0.])*scale)
        emf(ambient_C+max(power_W+[0.])*scale)
        first = traces["earliest"]["read_us"][i]+offset
        last = traces["latest"]["read_us"][i]+offset+width
        variation = sum(abs(dp)*_span(first-t,width) for t,dp in changes if t<last)
        span = min(history_limit,variation)*scale
        error = min(span,span**2/240)
        bias.append(error)
        low += min(0,w)*error
        high += max(0,w)*error

    def replay(path):
        windows = [[(path["read_us"][i]+offset+u)/1e6 for u in (0,width)]
                   for i,j,offset,width,w in terms]
        rows = gate(**nominal,times_s=[t/1e6 for t in times_us],power_W=power_W,
                    windows_s=windows,nodes=nodes)["windows"]
        codes = []
        for row, (_,j,*_), gap in zip(rows, terms, bias):
            value = ambient_C+row["mean_K"][j]
            err = row["inversion_bound_K"][j]
            codes.append(_codes([value-err,value+err+gap],q,q/2))
        return dict(path, nominal_codes=codes,
                    nominal_difference=[sum(min(w*a,w*b) for w,(a,b) in zip(weights,codes)),
                                        sum(max(w*a,w*b) for w,(a,b) in zip(weights,codes))])

    return dict(feasible=True, mean_contrast_K=result["outer_K"], bias_bound_K=bias,
                indication_contrast_K=[low,high], quantum_K=q,
                difference_codes=_codes([low,high],q,sum(map(abs,weights))*q/2),
                low=replay(result["low"]), high=replay(result["high"]))

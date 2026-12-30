"""Compare candidate Type T display laws against paired voltage and temperature logs."""

from bisect import bisect_left
from functools import lru_cache

from .type_t import emf, temperature, _bounds
from .type_t_calibration import _interval


# NIST Monograph 175, Appendix A, Table A9.1. Inputs are microvolts.
_NEGATIVE = (0.,.025949192,-2.1316967e-7,7.9018692e-10,4.2527777e-13,
             1.3304473e-16,2.0241446e-20,1.2668171e-24)
_POSITIVE = (0.,.025928,-7.602961e-7,4.637791e-11,-2.165394e-15,
             6.048144e-20,-7.293422e-25)


def _approximate(v):
    result = 0.
    for c in reversed(_NEGATIVE if v<0 else _POSITIVE):
        result = result*v+c
    return result


@lru_cache(maxsize=1)
def _table():
    return tuple(round(emf(t)) for t in range(-200,401))


def _linear(v):
    values = _table()
    i = max(1,bisect_left(values,v))
    return i-201+(v-values[i-1])/(values[i]-values[i-1])


def _compare(samples, convert):
    intervals = {}
    for k,(a,b),(u,v) in samples:
        intervals[k] = [a-convert(v),b-convert(u)]
    first = max(intervals,key=lambda k: intervals[k][0])
    last = min(intervals,key=lambda k: intervals[k][1])
    low,high = intervals[first][0],intervals[last][1]
    return dict(zero_matches=sum(l<=0<=r for l,r in intervals.values()),
                max_gap_K=max(0.,low,-high),
                bias_K=[low,high] if low<=high else None,
                minimax_bias_K=(low+high)/2,extra_K=max(0.,(low-high)/2),
                active=[first,last])


def solve(*, source, pairs):
    """Check indication = conversion(compensated voltage) + constant bias in K."""
    if not isinstance(source,str) or not source.strip() or not isinstance(pairs,dict) or not pairs:
        raise ValueError("describe the source and supply named reading pairs")
    samples = []
    for k,row in pairs.items():
        if (not isinstance(k,str) or not k.strip() or not isinstance(row,dict)
                or row.keys()!={"indicated_C","compensated_uV"}):
            raise ValueError("each pair needs a name, indicated_C and compensated_uV")
        indicated = _bounds(row["indicated_C"],"indicated_C")
        volts = _interval(row["compensated_uV"])
        if (volts[0]<max(-5603,emf(-200.),_table()[0])
                or volts[1]>min(20872,emf(400.),_table()[-1])):
            raise ValueError("check compensated voltage against all three supported domains")
        samples.append((k,indicated,tuple(map(float,volts))))
    return dict(source=source,count=len(samples),reference=_compare(samples,temperature),
                inverse_fit=_compare(samples,_approximate),rounded_table=_compare(samples,_linear))

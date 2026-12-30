"""Bound every fixed pair of thermometer lags in a rectangle."""

from fractions import Fraction as F
from math import e, exp, pi, sin, sqrt

from .fin_sensor import _number, solve


def _range(pair):
    if not isinstance(pair,list) or len(pair)!=2 or not 0<=_number(pair[0])<=_number(pair[1]):
        raise ValueError("use two ordered nonnegative lag limits per probe")
    return pair


def _price(weights,t,peak,gain,gaps):
    # Pair zero-sum shifts against the total variation of the impulse.
    # Leave any net mass on the final sample.
    total = running = transport = F(0)
    for i,w in enumerate(weights):
        running += _number(w)
        total += abs(_number(w))
        if i+1<len(weights):
            transport += abs(running)*(_number(t[i+1])-_number(t[i])+F(gaps[i]))
    return min(gain*float(total),gain*float(abs(running))+2*peak*float(transport))


def cover(near,far,cells,**case):
    if type(cells) is not int or cells<1:
        raise ValueError("give a positive far lag cell count")
    a,b = _range(near)
    l,r = _range(far)
    if l<=0 or not case["near_K"] or case["near_K"][0]!=case["ambient_K"]:
        raise ValueError("lag ranges require positive far lag and ambient initial indication")
    if case["quantum_K"] and not case["subtract_initial"]:
        raise ValueError("subtract initial reading for rounded lag ranges")
    grid = [l]+[l+(r-l)*(i/cells) for i in range(1,cells)]+[r]
    rows = []
    for n in sorted(set((a,b))):
        previous = solve(**case,near_lag_s=n,far_lag_s=l)["contrasts"]
        t,y = case["times_s"],case["near_K"]
        alpha = case["diffusivity_m2_s"]
        left = min(row[0] for row in case["far_bins"])
        k = pi/(2*case["length_m"])
        peak = 6**1.5*exp(-1.5)/sqrt(4*pi)*alpha*(k/sin(k*left))**2
        mu = sqrt(case["loss_per_s"]/alpha)
        gain = (exp(-mu*left)+exp(-mu*(2*case["length_m"]-left)))/(
            1+exp(-2*case["length_m"]*mu))
        gaps = [0.]*(len(t)-1)
        if case["clock_uncertainty"] is not None:
            from ._fin_timing import timing
            gaps = timing(case["clock_uncertainty"],t)[2]
        prices = [_price(c,t,peak,gain,gaps) for c in case["contrasts"]]
        slope = max((abs(y[i+1]-y[i])+case["quantum_K"])/(t[i+1]-t[i]-gaps[i])
                    for i in range(len(t)-1))
        for u,v in zip(grid,grid[1:]):
            following = solve(**case,near_lag_s=n,far_lag_s=v)["contrasts"]
            q = n/u
            residual = max(abs(1-q),abs(1-n/v))
            curvature = (2*slope/u*(q*2/e+residual*4/e**2)
                         +8*case["near_error_K"]*(q+residual)/u**2)
            bounds = []
            for x,z,cost in zip(previous,following,prices):
                low = min(x["lower"]["value_K"],z["lower"]["value_K"])
                high = max(x["upper"]["value_K"],z["upper"]["value_K"])
                extra = (v-u)**2/8*curvature*cost
                bounds.append(dict(range_K=[low-extra,high+extra],interpolation_K=extra))
            rows.append(dict(near_lag_s=n,far_lag_s=[u,v],contrasts=bounds))
            previous = following
    spans = [[fn(row["contrasts"][i]["range_K"][j] for row in rows)
              for j,fn in enumerate((min,max))] for i in range(len(prices))]
    return dict(cells=rows,ranges_K=spans,spatial_norm=prices,near_slew_K_s=slope)

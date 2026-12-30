"""Statically admissible shear corrections for the synthetic guide coupon."""
import argparse
import json

import numpy as np

from benchmarks.stop_ritz import E, K, L, W, MODEL
from os_physics import _guide_stress as kernel
from os_physics._guide_stress import _cells, tensor


def _shears(x, p):
    return kernel._shears(x, p, L, W)


def elastic(x, p, u):
    return kernel.elastic(x, p, u, MODEL)


def study(degree=5, pixels=64, panels=64, skew_nm=-.25, load_N=.5, gap_nm=0.):
    """Continuum weak-form comparison. Excludes arithmetic error."""
    if degree < 3 or pixels < 1 or panels < 1:
        raise ValueError("need degree >= 3 and positive pixel and panel counts")
    x, scale, remainder = kernel.space(degree, MODEL)
    times = np.linspace(0., .5, panels+1)
    u, end = kernel.trials(degree, skew_nm*1.e-9, load_N, times, gap_nm*1.e-9, MODEL)
    rows = [kernel.snapshot(degree, x, scale, remainder, pixels, skew_nm*1.e-9, load_N, t, v, a, gap_nm*1.e-9, MODEL)
            for t, v, a in zip(times, u, end)]
    d, moments, bulk, variance, upper = map(np.array, zip(*rows))
    opening = -upper[-1]
    if opening <= 0:
        raise ValueError("trial does not prove a positive tail clearance")
    # On the tails trial pressure is zero and trial slack at least
    # opening. Integrate the bound over both tails of the 10 s ramp.
    tails = 9.*bulk[-1]/(4*opening)
    # s runs linearly in squared time after the crest. Average the
    # endpoint bounds with mean s. Integrate both halves together.
    beta = 1/(2*np.arange(panels)+1)
    m = .5-beta/6
    def blend(values):
        return (1-m)*values[:-1]+m*values[1:]
    switch = W**2*np.mean(np.maximum(0., -d[:-1]*d[1:]), axis=(1, 2))
    square = K*blend(bulk)/4+K**2*(blend(variance)/4+(1/6-beta**2/30)*switch)
    values = np.array([blend(col).mean() for col in moments.T])
    radius = np.sqrt(square).mean()*W*np.array([1., W/np.sqrt(12), W/np.sqrt(12)])
    low = values-radius-tails*np.array([0., W/2, W/2])
    high = values+radius+tails*np.array([1., W/2, W/2])
    low[0] = max(0., low[0])
    offset = None
    if low[0] > 0.:
        ratios = np.stack([low[1:], high[1:]], axis=1)[:, :, None]/np.array([low[0], high[0]])
        offset = np.column_stack([ratios.min(axis=(1, 2)), ratios.max(axis=(1, 2))]).tolist()
    return dict(degree=degree, pixels=pixels, panels=panels, skew_nm=skew_nm, load_N=load_N, gap_nm=gap_nm,
                impulse_N_s=[float(low[0]), float(high[0])], offset_m=offset,
                centered_moment_N_m_s=np.column_stack([low[1:], high[1:]]).tolist(),
                tail_clearance_m=float(opening), tail_impulse_upper_N_s=float(tails),
                max_bulk_J=float(max(bulk)), max_variance_m4=float(max(variance)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", type=int, default=5)
    parser.add_argument("--pixels", type=int, default=64)
    parser.add_argument("--panels", type=int, default=64)
    parser.add_argument("--skew-nm", type=float, default=-.25)
    parser.add_argument("--gap-nm", type=float, default=0., help="change from nominal gap")
    parser.add_argument("--load-N", type=float, default=.5)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))

"""Retrospective temperature gaps in the NIST Hahn copper observations."""
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator


def observations():
    path = Path(__file__).parent/"data/copper/hahn.csv"
    table = np.loadtxt(path, delimiter=",", skiprows=1)
    if table.shape != (236,2) or not np.isfinite(table).all():
        raise ValueError("expected 236 NIST observations")
    return table.T


def gap(temperature, coefficient, low_K, high_K):
    """Withhold [low_K,high_K) before combining training replicates."""
    t, y = np.asarray(temperature,float), np.asarray(coefficient,float)
    if (t.ndim != 1 or t.shape != y.shape or not len(t) or not np.isfinite([t,y]).all()
            or not 0 < min(t) < low_K < high_K <= max(t)):
        raise ValueError("give aligned observations bracketing a temperature gap")
    test = (t >= low_K) & (t < high_K)
    if not test.any():
        raise ValueError("empty held-out gap")
    knots, ids, counts = np.unique(t[~test], return_inverse=True, return_counts=True)
    values = np.bincount(ids, weights=y[~test])/counts
    predictions = dict(linear=np.interp(t[test],knots,values),
                       pchip=PchipInterpolator(knots,values,extrapolate=False)(t[test]),
                       constant=np.full(test.sum(),y[~test].mean()))
    scores = {}
    for method, pred in predictions.items():
        error = pred-y[test]
        scores[method] = dict(rmse=float(np.sqrt(np.mean(error**2))),bias=float(error.mean()),
                              peak_abs=float(np.max(abs(error))))
    return dict(gap_K=[low_K,high_K], train=int((~test).sum()), knots=len(knots),
                withheld=int(test.sum()), scores=scores)


def study():
    t, y = observations()
    return dict(source="Thomas Hahn, NIST", coefficient_units="as reported, multiplier unspecified",
                temperature_K=[float(min(t)),float(max(t))],
                gaps=[gap(t,y,a,b) for a,b in ((60,100),(200,300),(600,700))])


if __name__ == "__main__":
    print(json.dumps(study(),indent=2,allow_nan=False))

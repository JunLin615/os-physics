"""Track synthetic two-site folds in the x share at fixed 1 W."""
import argparse
import json

import numpy as np
from scipy.optimize import brentq, root

from .feedback_pair import absorbed, growth
from .feedback_transient import path


def balance(t, share):
    u = t-60*absorbed(t, share)
    return float(u-300-60*(absorbed(u, 1-share)+absorbed(t, share)))


def equations(v, h):
    t, share = v
    return [balance(t, share), (balance(t+h, share)-balance(t-h, share))/(2*h)]


def turns(n, h):
    if type(n) is not int or n < 2 or not 0 < h < 1:
        raise ValueError("check seed count and derivative step")
    found, failed, outside = [], 0, 0
    for t in np.linspace(300, 360, n+1):
        for f in np.linspace(0, 1, n+1):
            r = root(equations, [t, f], args=(h,), tol=1e-11)
            if not r.success or max(abs(r.fun)) > 1.e-8:
                failed += 1
                continue
            x, share = map(float, r.x)
            u = float(x-60*absorbed(x, share))
            if not (0 < share < 1 and 300+h < x < 360-h and 300 < u < 360):
                outside += 1
                continue
            if not any(abs(x-b) < 1e-6 and abs(share-c) < 1e-8 for a, b, c in found):
                found.append((u, x, share))
    return sorted(found), failed, outside


def neighbors(x, share, delta=1e-7, radius=.05, *, dynamic=False):
    """Split at the candidate temperature to avoid losing a close pair."""
    from .feedback_roots import problem
    from .feedback_stack import power

    _, beam, law = problem()
    if not (0 < delta < min(share, 1-share) and 0 < radius < min(x-300, 360-x)):
        raise ValueError("probe inside the modeled window")
    for f in (share-delta, share+delta):
        points = [x-radius, x, x+radius]
        vals = [balance(t, f) for t in points]
        row = dict(share=f, samples_K=points, residuals_K=vals, roots=[])
        for a, b, y, z in zip(points, points[1:], vals, vals[1:]):
            if y*z > 0:
                continue
            t = brentq(balance, a, b, args=(f,), xtol=1e-12)
            if row["roots"] and row["roots"][-1]["pair_K"][1] == t:
                continue
            pair = [float(t-60*absorbed(t, f)), t]
            hit = dict(pair_K=pair)
            row["roots"].append(hit)
            try:
                if not 300 <= pair[0] <= 360:
                    raise ValueError("origin outside law")
                q = [power(dict(beam["rays"][0], power_W=w), beam["stack"], temp-300,
                           law["dn_per_K"], law["dk_per_K"])[2]
                     for temp, w in zip(pair, (1-f, f))]
                hit["matrix_residual_K"] = (np.subtract(pair, 300)-60*np.array([[1, 1], [1, 2]]) @ q).tolist()
                hit["growth_per_s"] = growth(pair, f, .0001)
                if dynamic:
                    hit["paths"] = [path(pair, f, s, .01, "DOP853") for s in (-.001, .001)]
            except (RuntimeError, ValueError) as exc:
                hit["unresolved"] = str(exc)
        yield row


def study(n=8, h=.0001, dynamic=False):
    found, failed, outside = turns(n, h)
    return dict(n=n, h_K=h, failed_seeds=failed, outside=outside,
                candidates=[dict(pair_K=[u, x], share=f,
                                 sides=list(neighbors(x, f, dynamic=dynamic))) for u, x, f in found])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=8)
    parser.add_argument("--h", type=float, default=.0001)
    parser.add_argument("--dynamic", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))

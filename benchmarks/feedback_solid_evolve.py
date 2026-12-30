"""Direct nonlinear midpoint perturbations about moving prism candidates."""
import argparse
import json

import numpy as np
from scipy.linalg import eig, cho_factor, cho_solve

from .feedback_solid_follow import follow
from .feedback_solid_modes import model


def advance(start, H, C, heat, duration, count, budget=20):
    """Prescribed rear temperature, signed optical source at the implicit midpoint."""
    if type(count) is not int or count < 1 or not 0 < duration < np.inf:
        raise ValueError("positive steps and duration required")
    dt = duration/count
    factor = cho_factor(2*C+dt*H)
    current = start.copy()
    supplied = rejected = 0.
    calls = []
    for i in range(count):
        mid = current
        for k in range(budget):
            q = heat(mid)
            target = cho_solve(factor, 2*C @ current+dt*q)
            if abs(target-mid).max() < 1e-12:
                break
            mid = target
        else:
            raise RuntimeError(f"midpoint feedback unresolved at step {i}")
        calls.append(k+1)
        current = 2*target-current
        supplied += dt*q.sum()
        rejected += dt*(H @ target).sum()
    stored = (C @ (current-start)).sum()
    return current, dict(iterations=calls, input_J=float(supplied), conduction_J=float(rejected),
                         storage_J=float(stored), balance_J=float(supplied-rejected-stored))


def check(row, counts=(4, 8), amplitude=.001, duration=.0002, h=.0001):
    if "unresolved" in row:
        return dict(unresolved=row["unresolved"])
    if not 0 < amplitude < np.inf or not 0 < h < np.inf:
        raise ValueError("positive amplitude and slope increment required")
    d, H, C, heat, _, _ = model(row)
    gradient = np.column_stack([(heat(d+e)-heat(d-e))/(2*h) for e in h*np.eye(len(d))])
    rates, vectors = eig(gradient-H, C)
    i = np.argmax(rates.real)
    if rates[i].imag:
        raise ValueError("requires a real leading mode")
    v = vectors[:, i].real
    node = np.argmax(abs(v))
    v = v/v[node]
    gain = float(np.exp(duration*rates[i].real))
    result = dict(duration_s=duration, amplitude_K=amplitude, h_K=h,
                  linear_gain=gain, free_index=int(node), paths=[])
    for count in counts:
        for sign in (-1, 1):
            path = dict(steps=count, sign=sign)
            result["paths"].append(path)
            try:
                final, info = advance(d+sign*amplitude*v, H, C, heat, duration, count)
                offset = final-d
                path.update(info, gain=float(offset[node]/(sign*amplitude)),
                            max_linear_difference_K=float(abs(offset-sign*amplitude*gain*v).max()))
            except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
                path.update(unresolved=str(exc))
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, default=4)
    p.add_argument("--depth", type=int, default=2)
    p.add_argument("--order", type=int, default=3)
    p.add_argument("--watts", type=float, default=4.)
    p.add_argument("--seeds", type=float, nargs="+", default=[301., 307., 311., 313.])
    p.add_argument("--counts", type=int, nargs="+", default=[4, 8])
    p.add_argument("--amplitude", type=float, default=.001)
    p.add_argument("--duration", type=float, default=.0002)
    args = p.parse_args()
    for seed in args.seeds:
        row = follow(args.n, args.depth, args.order, args.watts, seed)
        try:
            row["perturbation"] = check(row, args.counts, args.amplitude, args.duration)
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            row["perturbation"] = dict(unresolved=str(exc))
        print(json.dumps(row, allow_nan=False), flush=True)

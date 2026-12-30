"""Follow symmetric moving states with midpoint temperature fixed and watts free."""
import argparse
import json

import numpy as np
from scipy.optimize import root

from .feedback_solid import L
from .feedback_solid_dual_clip import paired, symmetric_prism
from .feedback_solid_moving_search import moving_system


def basis(x):
    index = {tuple(p): i for i, p in enumerate(x)}
    try:
        swap = np.array([index[y, x0, z] for x0, y, z in x])
        center = index[L/2, L/2, 0.]
    except KeyError as exc:
        raise ValueError("need reflected support and a midpoint") from exc
    eye = np.eye(len(x))
    ids = np.arange(len(x))
    even = (eye+eye[swap])[ids <= swap].T
    odd = (eye-eye[swap])[ids < swap].T
    if not odd.shape[1]:
        raise ValueError("no odd active direction")
    return center, even/np.linalg.norm(even, axis=0), odd/np.sqrt(2.)


def scan(n=6, depth=4, order=3, rises=(7., 10., 13., 16., 19.), step=.0001):
    if not 0 < step < 1:
        raise ValueError("need increment between zero and one kelvin")
    case = symmetric_prism(n, depth)
    _, free, active, _, profile, _, residual = moving_system(
        n, depth, order, 1., case=case, lighting=paired(case))
    x = np.array(case["structure"]["nodes_m"])[free[active]]
    center, even, odd = basis(x)
    start = even.T @ (profile/profile[center])
    rows = []

    def response(d):
        return d-residual(d)

    for rise in rises:
        row = dict(midpoint_rise_K=rise)
        rows.append(row)
        try:
            if not 0 < rise < 60:
                raise ValueError("midpoint rise must lie in (0,60) K")

            def equation(z):
                f = response(even @ z)
                return z-(rise/f[center])*(even.T @ f)

            fit = root(equation, rise*start, tol=1e-10)
            d = even @ fit.x
            f = response(d)
            watts = rise/f[center]
            error = max(abs(d-watts*f).max(), abs(d[center]-rise))
            row.update(residual_K=float(error), calls=fit.nfev)
            if not fit.success or not watts > 0 or error > 1e-7:
                raise RuntimeError("symmetric balance unresolved: "+fit.message)
            start = fit.x/rise
            J = np.column_stack([v-watts*(response(d+step*v)-response(d-step*v))/(2*step)
                                 for v in odd.T])
            A = odd.T @ J
            sign, _ = np.linalg.slogdet(A)
            row.update(incident_W=float(watts), peak_K=float(300.+d.max()),
                       active_rise_K=d.tolist(), determinant_sign=float(sign),
                       leakage=float(np.linalg.norm(even.T @ J, 2)),
                       minimum_singular=float(np.linalg.svd(A, compute_uv=False)[-1]))
        except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
    return dict(n=n, depth=depth, order=order, step_K=step, odd=odd.shape[1],
                active_nodes=free[active].tolist(), rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=6)
    parser.add_argument("--depth", type=int, default=4)
    parser.add_argument("--order", type=int, default=3)
    parser.add_argument("--step", type=float, default=.0001)
    parser.add_argument("--rises", type=float, nargs="+", default=list(range(5, 26)))
    print(json.dumps(scan(**vars(parser.parse_args())), allow_nan=False))

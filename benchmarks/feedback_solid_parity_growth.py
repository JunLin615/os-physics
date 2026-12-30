"""Compare full, even and odd thermal growth for paired moving quadratures."""
import argparse
import json

import numpy as np
from scipy.linalg import eig

from .feedback_solid import L
from .feedback_solid_dual_clip import paired, symmetric_prism
from .feedback_solid_intersections import release, scan, basis
from .feedback_solid_trace_growth import rates


def sectors(even, odd):
    def check(J, C, H, action):
        result = {}
        for name, Q, other in (("even", even, odd), ("odd", odd, even)):
            values, modes = eig(Q.T @ J @ Q, Q.T @ C @ Q)
            i = int(np.argmax(values.real))
            lam, v = values[i], Q @ modes[:, i]
            change = action(v.real)
            if lam.imag != 0:
                change = change+1j*action(v.imag)
            defect = change-H @ v-lam*(C @ v)
            result[name] = dict(real_per_s=float(lam.real), imag_per_s=float(lam.imag),
                                direct_residual_W_K=float(np.linalg.norm(defect)),
                                coupling_W_K=float(np.linalg.norm(other.T @ J @ Q, 2)),
                                capacity_coupling_J_K=float(np.linalg.norm(other.T @ C @ Q, 2)))
        return result
    return check


def growth(states, steps=(.001, .0001)):
    case = symmetric_prism(states["n"], states["depth"])
    x = np.array(case["structure"]["nodes_m"])
    _, even, odd = basis(x[x[:, 2] < L])
    return rates(states, steps, case=case, lighting=paired(case), sectors=sectors(even, odd))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=6)
    parser.add_argument("--depth", type=int, default=4)
    parser.add_argument("--order", type=int, default=3)
    parser.add_argument("--rises", type=float, nargs="+", default=[8., 9., 12., 13., 16., 17.])
    parser.add_argument("--watts", type=float, default=2.8)
    args = parser.parse_args()
    source = scan(args.n, args.depth, args.order, args.rises)
    result = release(source, args.watts, skew=0.)
    result["growth"] = growth(result["released"])
    print(json.dumps(result, allow_nan=False))

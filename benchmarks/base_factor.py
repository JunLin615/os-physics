"""Matrix-free Q2 dynamics for multiple sensors at shared clock witnesses."""
import argparse
import json

import numpy as np

from .base_critical import support
from .base_hex import _trace, assemble, footprint
from .base_matrix import _inverse, _line, real, taylor
from .base_rates import bound


def axes(n, transverse):
    counts = (n, n, n) if transverse is None else (n, *transverse)
    if len(counts) != 3 or any(type(m) is not int or m < 1 for m in counts):
        raise ValueError("need positive integer divisions on each axis")
    return counts


class Elastic:
    """Apply M^-1 K in component-major order, without forming 3D matrices."""

    def __init__(self, n, *, transverse=None):
        _, ny, nz = axes(n, transverse)
        self.shape = (3, 4*n, 2*ny+1, 2*nz+1)
        self.factors = []
        self.grams = []
        for d, cells in enumerate((2*n, ny, nz)):
            start = int(d == 0)
            m, k, b = _line(cells, real(2 if d == 0 else 1)/(10*cells))
            self.grams.append(m[start:, start:])
            inv = _inverse(self.grams[-1])
            # Rigid inertial loads include the moving clamp columns.
            if d == 0:
                x = inv @ m[1:].sum(axis=1)
                self.base = np.kron(np.eye(3, dtype=real),
                                    np.repeat(x, (2*ny+1)*(2*nz+1))[:, None])
            self.factors.append(tuple(inv @ a[start:, start:] for a in (k, b, b.T)))

    def mass(self, u):
        """Consistent mass action in the same free component ordering."""
        a = u.reshape(self.shape)
        for d, m in enumerate(self.grams, start=1):
            a = np.moveaxis(np.moveaxis(a, d, -1) @ m.T, -1, d)
        return 1200*a.ravel()

    def __matmul__(self, u):
        def apply(a, d, kind):
            # Apply one axis factor to the three-dimensional array.
            return np.moveaxis(np.moveaxis(a, d, -1) @ self.factors[d][kind].T, -1, d)

        u = u.reshape(self.shape)
        result = np.zeros_like(u, dtype=real)
        # lambda = mu = 480000 Pa. Collect both mixed terms before
        # applying the remaining derivative in the test direction.
        for i in range(3):
            first, second = np.zeros_like(result[:2])
            for j in range(3):
                result[i] += (3 if i == j else 1)*apply(u[i], j, 0)
                if j != i:
                    first += apply(u[j], j, 2)
                    second += apply(u[j], j, 1)
            result[i] += apply(first, i, 1)+apply(second, i, 2)
        return 400*result.ravel()


def _mean(n, start, stop):
    """Gauss integration of the Q2 trace on each clipped cell."""
    result = np.zeros(2*n+1, dtype=real)
    h = real(1)/(10*n)
    for j in range(n):
        a, b = max(real(start), j*h), min(real(stop), (j+1)*h)
        if b <= a:
            continue
        for sign in (-1, 1):
            t = (a+b+sign*(b-a)/np.sqrt(real(3)))/h-(2*j+1)
            result[2*j:2*j+3] += (b-a)*np.array([t*(t-1), 2*(1-t*t), t*(t+1)])
    return result/result.sum()


def sensors(n):
    boxes = dict(full=(0., .1, 0., .1), center=(.04, .06, .04, .06),
                 y=(.075, .095, .04, .06), z=(.04, .06, .075, .095),
                 edge=(.08, .1, .04, .06), half=(.09, .11, .04, .06))
    return _weights(n, boxes, {"half"})


def _weights(n, boxes, partial, *, transverse=None):
    _, ny, nz = axes(n, transverse)
    rows = {k: footprint(box, allow_partial=k in partial) for k, box in boxes.items()}
    weights = np.zeros((len(rows), 3, 4*n, 2*ny+1, 2*nz+1), dtype=real)
    for w, row in zip(weights, rows.values()):
        a, b, c, d = row["active_m"]
        w[2, -1] = 5*np.outer(_mean(ny, a, b), _mean(nz, c, d))
    return rows, weights.reshape(len(rows), -1)


def study(divisions=3):
    if np.finfo(real).nmant <= 52:
        raise RuntimeError("extended precision required")
    action = Elastic(divisions)
    rows, weights = sensors(divisions)
    _, _, times, drive, tau = support(1)
    damping = 216.83874299135
    m, k, load, w, _, order = assemble(divisions, return_permutation=True)
    clock = bound(*_trace(m, k, load, w, times, drive, damping, tau))
    pairs = dict(nominal=[.0065, .0145], minimum=clock["minimum"]["samples_s"],
                 maximum=clock["maximum"]["samples_s"])
    args = action, action.base, weights, times, drive, damping, tau, np.concatenate(list(pairs.values()))
    coarse = taylor(*args, .0001, 24)
    fine = taylor(*args, .00005, 32)
    if not np.isfinite([coarse, fine]).all():
        raise ArithmeticError("unresolved Taylor propagation")
    for j, name in enumerate(pairs):
        value = fine[2*j]-fine[2*j+1]
        change = value-(coarse[2*j]-coarse[2*j+1])
        for i, row in enumerate(rows.values()):
            row[name] = dict(reading_rad=float(value[i]), minus_center_rad=float(value[i]-value[1]),
                             step_change_rad=float(change[i]))
        if name != "nominal":
            rows["full"][name]["dop853_minus_taylor_rad"] = float(clock[name]["witness_rad"]-value[0])
    return dict(divisions=divisions, free_dofs=len(w), significand_bits=np.finfo(real).nmant+1,
                full_weight_error_per_m=float(abs(weights[0]-w[order]).max()),
                full_face_clocks_s=pairs, sensors=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=3)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))

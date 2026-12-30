"""Check both coupled-pair envelopes with independent slot exponentials."""
import json
from itertools import product

import mpmath as mp
import numpy as np
from scipy.linalg import expm

from os_physics.pulse_pair import asymmetric_pair


@mp.workdps(70)
def audit():
    return list(_cases())


def _cases():
    for p, q in [(1, 3), (2, 0), (0, 1)]:
        for h in [0., .5, 2.]:
            systems = [[[-p-h, h, x], [h/2, -q-h/2, y], [0, 0, 0]]
                       for x, y in [(0, 0), (4, 0), (0, 4)]]
            high = [mp.expm(mp.matrix(a)/8) for a in systems]
            low = [expm(np.array(a)/8) for a in systems]
            for shared in [False, True]:
                result = asymmetric_pair([1, 2], [p, 2*q], h, 1, [.25, .75],
                                         [[1, 0], [0, 2]], [[0, .5], [.5, 1]],
                                         [4, 4], shared=shared)
                a, b = result["modal_difference_K"]
                for i, j in product([0, 1], repeat=2):
                    if shared and i != j:
                        continue
                    x = mp.matrix([0, 0, 1])
                    y = np.array([0., 0., 1.])
                    for step in range(8):
                        active = (step%4 in (1, 2)) == bool(i if step < 4 else j)
                        k = (1+step//4) if active else 0
                        x = high[k] @ x
                        y = low[k] @ y
                    ref, value = x[0]-x[1], float(y[0]-y[1])
                    yield dict(rates=[p, q], link_W_K=h, shared=shared, center=[i, j],
                               difference_K=value, reference_K=mp.nstr(ref, 65),
                               error_K=float(value-ref), interval_K=[a, b],
                               outside=not a <= value <= b, strict=bool(a < value < b),
                               reference_inside=bool(a <= ref <= b))


if __name__ == "__main__":
    for row in audit():
        print(json.dumps(row, allow_nan=False))

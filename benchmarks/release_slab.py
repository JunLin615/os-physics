"""Cumulative heat entering two finite layers during a triangular release pulse."""
import json
import math

from mpmath import mp


def split(a, b, duration_s, *, digits=25, method="dehoog", rear_loss=False):
    """Each layer supplies k, volumetric heat capacity, depth, R and rear condition in SI."""
    if not 0 < duration_s < math.inf:
        raise ValueError("positive duration required")
    for k, capacity, depth, resistance, rear in (a, b):
        if (not all(0 < x < math.inf for x in (k, capacity, depth))
                or not 0 <= resistance < math.inf or rear not in ("fixed", "insulated")):
            raise ValueError("positive properties, nonnegative resistance and a supported rear required")

    def impedance(layer, s):
        k, capacity, depth, resistance, rear = layer
        gamma = mp.sqrt(s*capacity/k)
        factor = mp.tanh(gamma*depth) if rear == "fixed" else mp.coth(gamma*depth)
        return resistance+factor/(gamma*k)

    with mp.workdps(digits):
        t = mp.mpf(duration_s)

        def energy(s):
            # Extend the linear ramp beyond cutoff for the transform.
            # Causality leaves its integral through t unchanged.
            source = 2*(1-1/(t*s))/(t*s*s)
            za, zb = impedance(a, s), impedance(b, s)
            into_a = source*zb/(za+zb)
            if rear_loss:
                k, capacity, depth, _, _ = a
                return into_a/mp.cosh(depth*mp.sqrt(s*capacity/k))
            return into_a

        if rear_loss and a[-1] == "insulated":
            return 0.
        return float(mp.invertlaplace(energy, t, method=method))


def comparison():
    for rear in ("fixed", "insulated"):
        for depth in (1e-5, 1e-4, 1e-3):
            a = (9., 1e6, depth, 3e-5, rear)
            b = (1., 1e6, depth, 1e-5, rear)
            for active in (.001, .001/3):
                first = split(a, b, active)
                second = split(a, b, active, digits=35, method="talbot")
                rear_a = split(a, b, active, rear_loss=True)
                rear_b = split(b, a, active, rear_loss=True)
                yield dict(rear_a=rear_a, rear_b=rear_b, stored_a=first-rear_a,
                           stored_b=1-first-rear_b, rear=rear, depth_m=depth, active_s=active,
                           share_a=first, inversion_difference=second-first)


if __name__ == "__main__":
    for row in comparison():
        print(json.dumps(row, allow_nan=False))

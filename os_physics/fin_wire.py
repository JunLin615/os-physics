"""Predict from two lead shunts in the same linear thermal experiment."""
from math import pi, sin

from .fin_loaded import _positive, _array


def _disk(value, phase):
    vec = _array(value)
    if len(vec) != 3 or vec[2] < 0:
        raise ValueError("use [real, imaginary, nonnegative radius] in kelvin")
    x = complex(*vec[:2])
    return x, float(vec[2])+abs(x)*phase


def _read(frequency, *, lead_W_K, bead_K, remote_K, timing_radius_s=0.):
    b = _positive(lead_W_K, zero=True)
    chord = 2*sin(pi*min(.5, frequency*_positive(timing_radius_s, zero=True)))
    return b, *_disk(bead_K, chord), *_disk(remote_K, chord)


def _result(z, r):
    return [z.real, z.imag, r]


def solve(*, frequency_Hz, first, second, target_W_K):
    """One calibrated shunt changes. Return bead and remote temperature disks."""
    f = _positive(frequency_Hz, zero=True)
    a, A, da, X, dx = _read(f, **first)
    b, B, db, Y, dy = _read(f, **second)
    c = _positive(target_W_K, zero=True)
    if a == b:
        raise ValueError("supply two different known lead conductances")
    # Interpolate 1/bead and remote/bead, both affine in shunt.
    u, v = (b-c)/(b-a), (c-a)/(b-a)
    D = u*B+v*A
    floor = abs(D)-abs(u)*db-abs(v)*da
    if abs(A) <= da or abs(B) <= db or floor <= 0:
        return dict(resolved=False, reason="bead or interpolation denominator disk includes zero")
    C = A*B/D
    Z = (u*B*X+v*A*Y)/D
    # Bound perturbed numerator minus nominal result times perturbed denominator.
    dC = (abs(B-v*C)*da + abs(A-u*C)*db + da*db)/floor
    dZ = (abs(u)*(abs(X-Z)*db+(abs(B)+db)*dx) +
          abs(v)*(abs(Y-Z)*da+(abs(A)+da)*dy))/floor
    return dict(resolved=True, bead_K=_result(C, dC), remote_K=_result(Z, dZ),
                denominator_floor_K=floor)

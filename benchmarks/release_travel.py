"""Lag of a moving heat source on fixed planar solids, synthetic single mode."""
import json
import math

from .release_slab import moving_surface


def compare(speed_m_s):
    a = (9., 1e6, .0001, 3e-5, "fixed")
    b = (1., 1e6, .0001, 1e-5, "fixed")
    wave = math.tau/.001
    duration = .001
    result = dict(speed_m_s=speed_m_s, displacement_m=speed_m_s*duration)
    for name, left, right in (("a", a, b), ("b", b, a)):
        c, s = moving_surface(left, right, duration, wave, speed_m_s)
        c2, s2 = moving_surface(left, right, duration, wave, speed_m_s, digits=40)
        phase = math.atan2(s, c)
        result[name] = dict(amplitude_K=.125*math.hypot(c, s),
                            peak_modulo_m=(phase % math.tau)/wave if c or s else None,
                            change_K=.125*math.hypot(c2-c, s2-s))
    return result


def inversion_failure(cycles=25):
    """Reproduce undersampling beyond the supported single-cycle calculation."""
    from scipy.integrate import quad
    from .release_slab import _response

    q, t = math.tau/.001, .001
    slab = (1., 1e6, .01, 0., "fixed")
    omega = cycles*math.tau/t
    results = []
    for sine, trig in enumerate((math.cos, math.sin)):
        def kernel(u):
            return 2*u*u*math.exp(-1e-6*q*q*t*u*u)*trig(omega*t*(1-u*u))

        ref = quad(kernel, 0., 1., epsabs=1e-13, limit=300)[0]/(1000*math.sqrt(math.pi*t))
        values = [_response(slab, slab, t, d, "dehoog", False, q, omega, sine)
                  for d in (25, 50)]
        results.append(dict(half_space=ref, inversion=values))
    return dict(cycles=cycles, unresolved=results)


if __name__ == "__main__":
    for speed in (.25, .5, 1.):
        print(json.dumps(compare(speed), allow_nan=False))
    print(json.dumps(inversion_failure(), allow_nan=False))

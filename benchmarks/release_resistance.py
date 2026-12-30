"""Local semi-infinite heat split at separation under a prescribed release."""
import json
import math

from scipy.integrate import quad
from scipy.special import erfcx


def split(e_a, e_b, resistance_a, resistance_b, duration_s, *, falling=True):
    """Return cumulative shares at cutoff for triangular or constant heat input."""
    if (not all(math.isfinite(x) and x > 0 for x in (e_a, e_b, duration_s))
            or not all(math.isfinite(x) and x >= 0 for x in (resistance_a, resistance_b))):
        raise ValueError("positive effusivities and duration, nonnegative areal resistances required")
    total = resistance_a+resistance_b
    if not math.isfinite(total) or not math.isfinite(e_a+e_b):
        raise ValueError("unrepresentable parameter sum")
    ideal = [e_a/(e_a+e_b), e_b/(e_a+e_b)]
    if not total:
        return dict(ideal=ideal, initial=ideal, shares=ideal, quadrature_estimate=0.)
    initial = [resistance_b/total, resistance_a/total]
    scale = math.sqrt(duration_s)*(1/e_a+1/e_b)/total
    if not 0 < scale < math.inf:
        raise ValueError("unrepresentable diffusion scale")

    def weight(u):
        # u² is the normalized lag. Integrating the unit-step kernel
        # against a linear ramp gives weight 2*lag for falling power.
        return 4*u**3 if falling else 2*u

    def complement(u):
        x = scale*u
        return weight(u)*(math.erf(x)+math.expm1(-x*x)*erfcx(x))

    opts = dict(epsabs=0., epsrel=1e-11)
    early, err1 = quad(lambda u: weight(u)*erfcx(scale*u), 0., 1., **opts)
    late, err2 = quad(complement, 0., 1., **opts)
    shares = [early*x+late*y for x, y in zip(initial, ideal)]
    return dict(ideal=ideal, initial=initial, shares=shares, quadrature_estimate=err1+err2)


if __name__ == "__main__":
    for duration in (1e-5, 1e-3, .1):
        for falling in (False, True):
            result = split(3000., 1000., 3e-5, 1e-5, duration, falling=falling)
            print(json.dumps(dict(duration_s=duration, falling=falling, **result), allow_nan=False))

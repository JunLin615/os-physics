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


def collinear(shear_Pa, motion_m, cap_Pa, stiffness_Pa_m, e_a, e_b,
              resistance_a, resistance_b, duration_s):
    """Full conversion on a collinear affine path up to separation."""
    if (not all(math.isfinite(x) for x in (shear_Pa, motion_m, cap_Pa, stiffness_Pa_m))
            or abs(shear_Pa) > cap_Pa or cap_Pa <= 0 or stiffness_Pa_m <= 0):
        raise ValueError("finite collinear history within a positive starting cap required")
    trial = -motion_m*stiffness_Pa_m
    end = shear_Pa+trial
    if not math.isfinite(end):
        raise ValueError("unrepresentable trial stress")
    if not end:
        split(e_a, e_b, resistance_a, resistance_b, duration_s)
        return dict(active_s=0., release_J_m2=0., deposited_J_m2=[0., 0.])
    # The trial first exits on the side selected by its final sign.
    # Pressure and hence power then decline linearly until release.
    rate = cap_Pa+(trial if end > 0 else -trial)
    if not math.isfinite(rate):
        raise ValueError("unrepresentable slip rate")
    remaining = abs(end)/rate
    loss = .5*(remaining*cap_Pa)*(abs(end)/stiffness_Pa_m)
    active = remaining*duration_s
    response = split(e_a, e_b, resistance_a, resistance_b, active)
    return dict(active_s=active, release_J_m2=loss, response=response,
                deposited_J_m2=[loss*f for f in response["shares"]])


if __name__ == "__main__":
    for duration in (1e-5, 1e-3, .1):
        for falling in (False, True):
            result = split(3000., 1000., 3e-5, 1e-5, duration, falling=falling)
            print(json.dumps(dict(duration_s=duration, falling=falling, **result), allow_nan=False))
    for motion in (0., 1e-6):
        result = collinear(5e5, motion, 5e5, 1e12, 3000., 1000., 3e-5, 1e-5, .001)
        print(json.dumps(dict(motion_m=motion, **result), allow_nan=False))

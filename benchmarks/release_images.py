"""Finite-depth check on translating heat signals for identical layers."""
import json
import math

from scipy.integrate import quad


def response(layer, duration_s, wave_rad_m, speed_m_s, images):
    """Cosine/sine coefficients at cutoff per J/m². Both partners are identical."""
    k, capacity, depth, rear = layer
    if (not all(0 < x < math.inf for x in (k, capacity, depth, duration_s, wave_rad_m))
            or rear not in ("fixed", "insulated") or not math.isfinite(speed_m_s)
            or type(images) is not int or images < 0):
        raise ValueError("invalid slab, pulse or image count")
    sign = -1 if rear == "fixed" else 1
    diffusion = duration_s*k/capacity
    beta = depth**2/diffusion
    angle = wave_rad_m*speed_m_s*duration_s
    scale = 1/math.sqrt(math.pi*k*capacity*duration_s)

    def kernel(x):
        if x == 0:
            return 0.
        reflected = math.fsum(sign**m*math.exp(-m*m*beta/x) for m in range(1, images+1))
        return math.sqrt(x)*math.exp(-diffusion*wave_rad_m**2*x)*(1+2*reflected)

    # Integrate at the prescribed frequency, then rotate from lag to source time.
    terms = []
    for mode in ("cos", "sin"):
        value, err, _, *failure = quad(kernel, 0., 1., weight=mode, wvar=angle,
                                       epsabs=1e-13, epsrel=1e-12, full_output=True)
        if failure:
            raise RuntimeError(failure[0])
        terms.append((value, err))
    (c, ec), (s, es) = terms
    signal = scale*complex(c, -s)*complex(math.cos(angle), math.sin(angle))
    log_tail = (math.log((4/3)*scale)-(images+1)**2*beta
                -math.log(-math.expm1(-(2*images+3)*beta)))
    tail = math.exp(log_tail)
    return dict(cosine=signal.real, sine=signal.imag, tail=tail or None,
                log_tail=log_tail, estimate=scale*(ec+es))


if __name__ == "__main__":
    for depth in (.01, .00001):
        for rear in ("fixed", "insulated"):
            for n in (0, 8, 24):
                row = response((1., 1e6, depth, rear), .001, math.tau/.001, 25., n)
                print(json.dumps(dict(depth_m=depth, rear=rear, images=n, **row), allow_nan=False))

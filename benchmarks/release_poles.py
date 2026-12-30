"""Subtract the oscillatory forcing poles before inverting the slab response."""
import json
import math

from mpmath import mp


def response(a, b, duration_s, wave_rad_m, speed_m_s, *, digits=25):
    """Surface cosine+i*sine coefficients on A per J/m² of translating ramp."""
    if (not 0 < duration_s < math.inf or not 0 < wave_rad_m < math.inf
            or not math.isfinite(speed_m_s)):
        raise ValueError("positive duration, positive wavenumber and finite speed required")
    for k, capacity, depth, resistance, rear in (a, b):
        if (not all(0 < x < math.inf for x in (k, capacity, depth))
                or not 0 <= resistance < math.inf or rear not in ("fixed", "insulated")):
            raise ValueError("invalid slab")

    def impedance(s, layer):
        k, capacity, depth, _, rear = layer
        gamma = mp.sqrt(s*capacity/k+mp.mpf(wave_rad_m)**2)
        factor = mp.tanh(gamma*depth) if rear == "fixed" else mp.coth(gamma*depth)
        return factor/(k*gamma)

    def transfer(s):
        za, zb = impedance(s, a), impedance(s, b)
        return za*(zb+b[3])/(za+a[3]+zb+b[3])

    with mp.workdps(digits):
        t = mp.mpf(duration_s)
        p = mp.j*wave_rad_m*speed_m_s
        value = transfer(p)
        slope = mp.diff(transfer, p)
        # Integrate the principal part analytically at t. The terms
        # proportional to value cancel when ramp power reaches zero.
        explicit = -2*mp.exp(p*t)*slope/t**2

        def real_transform(s, sine):
            g = transfer(s)

            def residual(pole, g0, g1):
                z = s-pole
                return 2/t*((g-g0)/z-((g-g0)/z-g1)/(t*z))

            plus = residual(p, value, slope)
            minus = residual(-p, mp.conj(value), mp.conj(slope))
            return (plus-minus)/(2*mp.j) if sine else (plus+minus)/2

        def invert(sine):
            return mp.invertlaplace(lambda s: real_transform(s, sine), t, method="dehoog")

        return complex(explicit+invert(False)+(mp.j*invert(True) if p else 0))


if __name__ == "__main__":
    from .release_modes import response as modes

    a = (9., 1e6, .0001, 3e-5, "fixed")
    b = (1., 1e6, .0001, 1e-5, "fixed")
    for speed in (1., 25.):
        args = (.001, math.tau/.001, speed)
        ref = response(b, a, *args)
        check = response(b, a, *args, digits=40)
        errors = [abs(modes(a, b, *args, n)[1]-ref) for n in (8, 32, 128)]
        print(json.dumps(dict(speed_m_s=speed, cosine=ref.real, sine=ref.imag,
                              change=abs(check-ref), errors=errors), allow_nan=False))

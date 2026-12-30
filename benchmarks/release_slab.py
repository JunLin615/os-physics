"""Cumulative heat entering two finite layers during a triangular release pulse."""
import json
import math

from mpmath import mp


def split(a, b, duration_s, *, digits=25, method="dehoog", rear_loss=False):
    """Each layer supplies k, volumetric heat capacity, depth, R and rear condition in SI."""
    return _response(a, b, duration_s, digits, method, rear_loss, None)


def surface(a, b, duration_s, wave_rad_m, *, digits=25, method="dehoog"):
    """A-side surface rise in K per J/m² of a single lateral cosine mode at cutoff."""
    if not 0 <= wave_rad_m < math.inf:
        raise ValueError("finite nonnegative wavenumber required")
    return _response(a, b, duration_s, digits, method, False, wave_rad_m)


def moving_surface(a, b, duration_s, wave_rad_m, speed_m_s, *, digits=25, method="dehoog"):
    """Cosine and sine rise coefficients for a translating cosine on stationary solids."""
    if not 0 < wave_rad_m < math.inf or not math.isfinite(wave_rad_m*speed_m_s):
        raise ValueError("finite positive wavenumber and finite angular frequency required")
    if abs(wave_rad_m*speed_m_s)*duration_s > math.tau:
        raise ValueError("multi-cycle inversion unresolved, use at most one wavelength")
    if not speed_m_s:
        return surface(a, b, duration_s, wave_rad_m, digits=digits, method=method), 0.
    return tuple(_response(a, b, duration_s, digits, method, False, wave_rad_m,
                           wave_rad_m*speed_m_s, sine) for sine in (False, True))


def _response(a, b, duration_s, digits, method, rear_loss, wave_rad_m, omega=0., sine=False):
    if not 0 < duration_s < math.inf:
        raise ValueError("positive duration required")
    for k, capacity, depth, resistance, rear in (a, b):
        if (not all(0 < x < math.inf for x in (k, capacity, depth))
                or not 0 <= resistance < math.inf or rear not in ("fixed", "insulated")):
            raise ValueError("positive properties, nonnegative resistance and a supported rear required")

    def impedance(layer, s):
        k, capacity, depth, resistance, rear = layer
        gamma = mp.sqrt(s*capacity/k+mp.mpf(wave_rad_m or 0)**2)
        factor = mp.tanh(gamma*depth) if rear == "fixed" else mp.coth(gamma*depth)
        return resistance, factor/(gamma*k)

    with mp.workdps(digits):
        t = mp.mpf(duration_s)

        def energy(s):
            # Extend the linear ramp beyond cutoff for the transform.
            # Causality leaves its integral through t unchanged.
            source = 2*(1-1/(t*s))/(t*s*s)
            ra, solid_a = impedance(a, s)
            rb, solid_b = impedance(b, s)
            za, zb = ra+solid_a, rb+solid_b
            into_a = source*zb/(za+zb)
            if wave_rad_m is not None:
                if omega:
                    # Shift the ramp transform by both imaginary frequencies
                    # so each spatial coefficient has a real time history.
                    def ramp(z):
                        return 2*(1-1/(t*z))/(t*z)

                    shift = mp.j*omega
                    plus, minus = ramp(s-shift), ramp(s+shift)
                    power = (plus-minus)/(2*mp.j) if sine else (plus+minus)/2
                    return power*zb/(za+zb)*solid_a
                return s*into_a*solid_a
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

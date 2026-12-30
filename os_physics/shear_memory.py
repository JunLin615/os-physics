"""Two Kelvin–Voigt layers sliding at a massless Coulomb interface."""
import math

import numpy as np


def _moments(x):
    """Averages of u=1-exp(-t/tau) and u² for 0<=t/tau<=x."""
    if x < .125:
        first = second = 0.
        term = 1.
        for j in range(1, 14):
            term *= -x/(j+1)
            first -= term
            second += (2**j-2)*term
        return first, second
    first = 1+math.expm1(-x)/x
    return first, 2*first-1-math.expm1(-2*x)/(2*x)


def pair_step(extension_m, stiffness_Pa_m, relaxation_s, duration_s, travel_m, cap_Pa):
    """Advance one material pair with common relaxation time and fixed cap.

    Positive travel drives A relative to B. Both bedding extensions are
    positive in compression of the tangential series chain. A cap of None
    means separated. Zero means frictionless contact. Return SI quantities
    per unit nominal area. Carry each extension with its material point.
    """
    e = np.asarray(extension_m, float)
    k = np.asarray(stiffness_Pa_m, float)
    tau = relaxation_s
    if (e.shape != (2,) or k.shape != (2,) or not np.isfinite(e).all()
            or not np.isfinite(k).all() or np.any(k <= 0)
            or not 0 < tau < math.inf or not 0 < duration_s < math.inf
            or not math.isfinite(travel_m)
            or (cap_Pa is not None and not 0 <= cap_Pa < math.inf)):
        raise ValueError("two finite extensions, positive stiffnesses, duration and relaxation, "
                         "finite travel and a nonnegative cap or None required")
    cap = 0. if cap_Pa is None else cap_Pa
    compliance = (1/k).sum()
    v = travel_m/duration_s
    initial = .5*k*e**2
    viscous = np.zeros(2)
    work = friction = slip = 0.
    pieces = []

    def advance(mode, dt, traction, slope):
        nonlocal e, work, friction, slip, viscous
        if dt <= 0:
            return
        # tau*e' + e = traction/k. For affine traction the rate is
        # r0 + (slope/k-r0)*(1-exp(-t/tau)).
        r0 = (traction/k-e)/tau
        diff = slope/k-r0
        x = dt/tau
        if x <= 1:
            u, square = _moments(x)
            delta = dt*(r0+diff*u)
            viscous += dt*k*tau*((r0+diff*u)**2+diff**2*(square-u*u))
            e = e+delta
        else:
            # Integrate in the decaying basis to retain the fast transient.
            decay = math.exp(-x)
            mean = (1-decay)/x
            variance = (.5*(1-decay**2)-mean*(1-decay))*tau
            viscous += k*tau*(dt*(slope/k-diff*mean)**2+diff**2*variance)
            final = (traction+slope*(dt-tau))/k+tau*diff*decay
            delta = final-e
            e = final
        work += v*dt*(traction+slope*dt/2)
        if mode == "slide":
            length = abs(v*dt-delta.sum())
            slip += length
            friction += cap*length
        pieces.append(dict(mode=mode, duration_s=float(dt), start_Pa=float(traction),
                           end_Pa=float(traction+slope*dt)))

    # Stick requires e_A'+e_B'=v. An initial slide can turn inward
    # once if the prescribed speed opposes relaxation-driven slip.
    left = duration_s
    trial = (e.sum()+tau*v)/compliance
    if cap_Pa is None:
        advance("open", left, 0., 0.)
        left = 0.
    elif abs(trial) > cap:
        limit = math.copysign(cap, trial)
        dt = left
        if trial*v < 0:
            dt = min(left, tau*math.log1p((trial-limit)*compliance/(-tau*v)))
        advance("slide", dt, limit, 0.)
        left -= dt
        trial = limit
    if left > 0:
        if v == 0:
            advance("stick", left, trial, 0.)
        else:
            limit = math.copysign(cap, v)
            dt = min(left, (limit-trial)*compliance/v)
            advance("stick", dt, trial, v/compliance)
            advance("slide", left-dt, limit, 0.)
    stored = .5*k*e**2
    residual = work-friction-viscous.sum()-(stored-initial).sum()
    return dict(extension_m=e.tolist(), stored_J_m2=stored.tolist(), viscous_J_m2=viscous.tolist(),
                slip_m=float(slip), friction_J_m2=float(friction), work_J_m2=float(work),
                residual_J_m2=float(residual), pieces=pieces)

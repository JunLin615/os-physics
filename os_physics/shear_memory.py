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


def pair_history(extension_m, stiffness_Pa_m, relaxation_s, intervals):
    """Prescribed bijections of equal-area pads with material memory.

    Supply two rows (A, B) of extensions and stiffnesses in material
    order. Each interval gives duration_s and three lists indexed by A:
    partner (B index), travel_m and cap_Pa (None while open). No reset or
    work is assigned to the instantaneous change of partner itself.
    """
    e = np.array(extension_m, float, copy=True)
    k = np.asarray(stiffness_Pa_m, float)
    if (e.ndim != 2 or e.shape[0] != 2 or not e.shape[1] or e.shape != k.shape
            or not np.isfinite(e).all() or not np.isfinite(k).all() or np.any(k <= 0)):
        raise ValueError("two rows of extensions and positive material stiffnesses required")
    n = e.shape[1]
    initial = .5*k*e**2
    rows = []
    for stage in intervals:
        partners = np.asarray(stage["partner"])
        travel, caps = stage["travel_m"], stage["cap_Pa"]
        if (partners.shape != (n,) or partners.dtype.kind not in "iu"
                or not np.array_equal(np.sort(partners), np.arange(n))
                or np.shape(travel) != (n,) or np.shape(caps) != (n,)):
            raise ValueError("one permutation, travel and cap per A pad required")
        pairs = []
        viscous = np.zeros_like(e)
        for i, j in enumerate(partners):
            indices = ([0, 1], [i, j])
            r = pair_step(e[indices], k[indices], relaxation_s, stage["duration_s"],
                          travel[i], caps[i])
            e[indices] = r["extension_m"]
            viscous[indices] = r["viscous_J_m2"]
            pairs.append(r)
        rows.append(dict(duration_s=float(stage["duration_s"]), partner=partners.tolist(),
                         travel_m=list(map(float, travel)),
                         cap_Pa=[None if c is None else float(c) for c in caps], pairs=pairs,
                         extension_m=e.tolist(), viscous_J_m2=viscous.tolist(),
                         mean_work_J_m2=math.fsum(r["work_J_m2"] for r in pairs)/n,
                         mean_friction_J_m2=math.fsum(r["friction_J_m2"] for r in pairs)/n,
                         mean_bulk_J_m2=float(viscous.sum()/n)))
    if not rows:
        raise ValueError("at least one interval required")
    stored = .5*k*e**2
    residual = math.fsum(r["mean_work_J_m2"]-r["mean_friction_J_m2"]-r["mean_bulk_J_m2"]
                         for r in rows)-(stored-initial).sum()/n
    return dict(intervals=rows, extension_m=e.tolist(), stored_J_m2=stored.tolist(),
                mean_residual_J_m2=float(residual))

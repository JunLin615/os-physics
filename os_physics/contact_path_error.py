"""Conditional error bounds for replacing moving material paths by chords."""
import math

import numpy as np

from .contact_partner import _partition


def _variation(numerator, denominator, a, b):
    """Endpoint chord, max deviation and total variation of the deviation.

    Rational cubic over positive quadratic. Remove the endpoint chord,
    factor the two known zeros and bound the remaining linear factor.
    """
    D = np.polynomial.polynomial
    h = b-a
    ends = D.polyval(np.array([a, b]), denominator)
    minimum = min(ends)
    if denominator[2] > 0.:
        centre = -denominator[1]/(2*denominator[2])
        if a < centre < b:
            minimum = min(minimum, D.polyval(centre, denominator))
    if minimum <= 0.:
        raise ArithmeticError("nonpositive projected area")
    derivative = max(abs(denominator[1]+2*t*denominator[2]) for t in (a, b))
    values = D.polyval(np.array([a, b]), numerator)/ends
    slope = (values[1]-values[0])/h
    # n - D*l = (t-a)(t-b)(P + t*Q)
    Q = numerator[3]-denominator[2]*slope
    P = numerator[2]-denominator[1]*slope-denominator[2]*(values[0]-a*slope)+(a+b)*Q
    amplitude = max(abs(P+a*Q), abs(P+b*Q))/minimum
    error = h*h*amplitude/4
    variation = 2*error+h**3/6*(abs(Q)+amplitude*derivative)/minimum
    return values, float(error), float(variation)


def bound(reference_yz_m, faces, platen_xyz_m, point_xyz_m, kn_Pa_m, kt_Pa_m, mu, *, steps=1, normalized=True):
    """Bound final shear and total covered work differences for one path.

    Assume common event times and preload, affine vertex motion, Coulomb
    flow and the same reset or carried-edge rule on both paths. Excludes
    floating errors and unresolved events. Use trace's chord count.
    """
    yz, x, q = [np.asarray(a, float) for a in (reference_yz_m, platen_xyz_m, point_xyz_m)]
    if (x.ndim != 3 or len(x) < 2 or yz.shape != (x.shape[1], 2)
            or q.shape != (len(x), 3) or not np.isfinite(yz).all()
            or type(steps) is not int or steps < 1 or type(normalized) is not bool
            or not all(0 < v < math.inf for v in (kn_Pa_m, kt_Pa_m, mu))):
        raise ValueError("matching paths, positive stiffnesses, friction and steps required")
    error = peak = work = 0.
    active = 0
    per_leg = []
    for j in range(len(x)-1):
        work = 0.
        spans, data = _partition(x[j:j+2], faces, q[j:j+2], 1.)
        for span in spans:
            if not span["active"]:
                if span["face"] is not None:
                    error = 0.
                continue
            bary, depth = data[span["face"]]
            face = np.asarray(faces)[span["face"]]
            # Shift the origin to a triangle vertex. Constant preload
            # translations do not affect the trial increments.
            trial = -kt_Pa_m*((yz[face]-yz[face[0]]).T @ bary)
            trial = np.pad(trial, ((0, 0), (0, 1)))
            cap = mu*kn_Pa_m*depth
            area = bary.sum(axis=0)
            knots = np.linspace(span["start_s"], span["end_s"], 2*steps+1)
            if np.any(np.diff(knots) <= 0.):
                raise ArithmeticError("unresolved event subdivision")
            for i, (a, b) in enumerate(zip(knots, knots[1:])):
                active += 1
                C, gap, dc = _variation(cap, area, a, b)
                C = np.maximum(C, 0.)
                components = [_variation(v, area, a, b) for v in trial]
                length = math.hypot(*(v[0][1]-v[0][0] for v in components))
                db = sum(v[2] for v in components)
                if not i:
                    work += C[0]*error
                # For each solution the normal flow magnitude integrates
                # to at most total trial travel plus total cap variation.
                flow = 2*(length+abs(C[1]-C[0]))+db+dc
                direct = math.sqrt(error**2+2*gap*flow)+db
                inside = min(direct, 2*(max(C)+gap))
                end = min(direct, 2*C[1])
                if normalized and max(C) > 0.:
                    # Compare with the chord solution radially rescaled
                    # to the true disk. The scaling is one at both ends
                    # with positive cap. At zero cap both stresses vanish.
                    ratio = 4*gap/(math.sqrt(C[0])+math.sqrt(C[1]))**2
                    scaled = error+db+dc+ratio*(length+abs(C[1]-C[0]))
                    inside = min(inside, scaled+gap)
                    end = min(end, scaled)
                peak = max(peak, inside)
                work += inside*length+(max(C)+gap)*db
                error = end
            work += C[1]*error
        per_leg.append(float(work/kt_Pa_m))
    return dict(chords=active, peak_shear_Pa=float(peak), end_shear_Pa=float(error),
                work_J_m2=math.fsum(per_leg), leg_work_J_m2=per_leg)

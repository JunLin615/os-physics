"""Continuous Coulomb return under an affine trial and positive affine cap."""
import math

import numpy as np
from scipy.integrate import quad, quad_vec
from scipy.optimize import brentq


def _on_disk(direction, cap):
    # Make returned samples admissible as the next input without changing
    # either cap or the strict input check.
    force = direction*cap
    norm = math.hypot(*force)
    if norm > cap:
        force *= math.nextafter(cap, 0.)/norm
    if math.hypot(*force) > cap:
        raise RuntimeError("unresolved rounding of boundary shear")
    return force.tolist()


def _edge_coefficients(s, b, start, stop, scale):
    """Resolve the represented quadratic when rounding hides an exit."""
    from fractions import Fraction

    c, d, unit = (Fraction(float(x)) for x in (start, stop, scale))
    u = [Fraction(float(x)) for x in s]
    v = [x+Fraction(float(y)) for x, y in zip(u, b)]
    return tuple(float(x/(unit*unit)) for x in
                 (sum(y*y for y in v)-d*d, sum(x*y for x, y in zip(u, v))-c*d,
                  c*c-sum(x*x for x in u)))


def advance(initial_Pa, change_Pa, start_Pa, end_Pa, stiffness_Pa_m, *, work=True):
    """One fixed material pair, straight tangential stroke, two in-plane components.

    change_Pa is the trial increment before return. Both cap endpoints must
    be positive. Initial shear must lie in the starting disk. Set work=False
    in equilibrium iterations to return only the end stress and slip onset.
    """
    return _advance(initial_Pa, change_Pa, start_Pa, end_Pa, stiffness_Pa_m, work=work)


def loss(initial_Pa, change_Pa, start_Pa, end_Pa, stiffness_Pa_m):
    """Dissipated J/m² for the same affine stroke, without slip quadrature."""
    return _advance(initial_Pa, change_Pa, start_Pa, end_Pa, stiffness_Pa_m,
                    work=True, loss_only=True)["loss_J_m2"]


def _advance(initial_Pa, change_Pa, start_Pa, end_Pa, stiffness_Pa_m, *, work, loss_only=False):
    if type(work) is not bool:
        raise ValueError("work must be boolean")
    s, b = np.asarray(initial_Pa, float), np.asarray(change_Pa, float)
    if (s.shape != (2,) or b.shape != (2,) or not np.isfinite([s, b]).all()
            or not all(0 < a < math.inf for a in (start_Pa, end_Pa, stiffness_Pa_m))):
        raise ValueError("finite shear vectors and positive caps and stiffness required")
    if math.hypot(*s) > start_Pa:
        raise ValueError("initial shear exceeds cap")
    end = s+b
    size = math.hypot(*end)
    scale = max(start_Pa, end_Pa, size)
    edge = None
    if size == end_Pa and np.any(b):
        values = _edge_coefficients(s, b, start_Pa, end_Pa, scale)
        if values[0] > 0. and values[2] >= 0.:
            edge = values
    if size <= end_Pa and edge is None:
        result = dict(shear_Pa=end.tolist(), onset=None)
        if work:
            result.update(slip_m=0., loss_J_m2=0.)
        return result
    # Multiply both trial and cap by 1/(1-t). In w=t/(1-t)
    # the disk boundary becomes A*w²+2*B*w-C=0. Use the exit root.
    u, v = s/scale, end/scale
    a, z = start_Pa/scale, end_Pa/scale
    A = (math.hypot(*v)-z)*(math.hypot(*v)+z)
    B = float(u @ v)-a*z
    C = max(0., (a-math.hypot(*u))*(a+math.hypot(*u)))
    if edge is not None:
        A, B, C = edge
    if A <= 0:
        raise RuntimeError("unresolved friction exit at roundoff scale")
    root = math.hypot(B, math.sqrt(A*C))
    w = C/(B+root) if B > 0 else (root-B)/A
    left = 1/(1+w)
    onset = w*left
    radius = left*start_Pa+onset*end_Pa
    n = (left*s+onset*end)/radius
    length = math.hypot(*b)
    slope = end_Pa-start_Pa
    if length == 0.:
        if not work:
            return dict(shear_Pa=_on_disk(n, end_Pa), onset=onset)
        slip = left*(-slope)/stiffness_Pa_m
        return dict(shear_Pa=_on_disk(n, end_Pa), onset=onset, slip_m=slip,
                    loss_J_m2=slip*(radius+end_Pa)*.5)
    axis = b/length
    perp = np.array([-axis[1], axis[0]])
    along, across = float(n @ axis), float(n @ perp)
    # On the rim, c=n.axis obeys c'=|b|(1-c²)/cap. Integrate
    # atanh(c), retaining the transverse sign even near reversal.
    offset = math.asinh(along/abs(across)) if across else math.copysign(math.inf, along)

    def angle(t):
        if not slope:
            return offset+length*left*t/radius
        cap = radius*(1-t)+end_Pa*t
        ratio = slope*left*t/radius
        log = math.log1p(ratio) if abs(ratio) < .5 else math.log(cap/radius)
        return offset+length*log/slope

    final = angle(1.)
    decay = math.exp(-abs(final))
    direction = math.tanh(final)*axis+math.copysign(2*decay/(1+decay**2), across)*perp
    if not work:
        return dict(shear_Pa=_on_disk(direction, end_Pa), onset=onset)

    if slope == 0. and offset >= 0.:
        # C times the log cosh change gives the plastic trial travel
        # in Pa. Use a ratio identity to preserve nearly tangential slip.
        x = length*left/radius
        c = math.tanh(offset)
        if x <= 1.:
            travel = radius*math.log1p(2*math.sinh(.5*x)**2+c*math.sinh(x))
        else:
            travel = length*left+radius*math.log1p(.5*(1-c)*math.expm1(-2*x))
        slip = travel/stiffness_Pa_m
        return dict(shear_Pa=_on_disk(direction, end_Pa), onset=onset, slip_m=slip,
                    loss_J_m2=slip*end_Pa)

    def rates(t):
        cap = radius*(1-t)+end_Pa*t
        flow = max(0., length*math.tanh(angle(t))-slope)
        return np.array([flow, flow*cap/max(radius, end_Pa)])

    # Split at rapid changes in direction, including initial boundary layers.
    angles = (offset+1, offset+8, offset+24, -24., -8., 0., 8., 24.)
    points = [brentq(lambda t: angle(t)-target, 0., 1.)
              for target in angles if offset < target < angle(1.)]
    if loss_only:
        # Scalar integration of the weighted flow avoids repeatedly
        # estimating a slip integral that the heat bins do not use.
        def power(t):
            cap = radius*(1-t)+end_Pa*t
            return max(0., length*math.tanh(angle(t))-slope)*(cap/max(radius, end_Pa))

        result = quad(power, 0., 1., points=points, epsabs=0., epsrel=1e-10, full_output=True)
        if len(result) == 3 and math.isfinite(result[0]):
            return dict(loss_J_m2=left*result[0]/stiffness_Pa_m*max(radius, end_Pa))
        # Retry a failed scalar quadrature with the full vector rule.
    integral, _, info = quad_vec(rates, 0., 1., points=points, epsrel=1e-10, full_output=True)
    if not info.success:
        raise RuntimeError("unresolved slip integral")
    slip, loss = left*integral/stiffness_Pa_m
    return dict(shear_Pa=_on_disk(direction, end_Pa), onset=onset, slip_m=float(slip),
                loss_J_m2=float(loss*max(radius, end_Pa)))

"""Rational dynamic work for a C1 trial reconstructed from proposed velocities."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
import json
from math import ceil, floor, prod

from .base_probe_airy import gradient, reduction, shifted
from .base_probe_continuum_clock import pulse, sqrt_up
from .base_probe_continuum_residual import trial
from .base_probe_tiles import solve
from .base_probe_weighted import compare
from .base_probe_rectangular import Average
from .base_probe_ritz_integrals import patch_rational


def primitive(coefficients, axis, end):
    """Negative primitive zero at the chosen face in physical coordinates."""
    result = defaultdict(int)
    for key, value in coefficients.items():
        degree = key[axis]
        factor = -value*Q(1, (10 if axis == 0 else 20)*(2*degree+1))
        result[shifted(key, axis, degree+1)] += factor
        if degree:
            result[shifted(key, axis, degree-1)] -= factor
        else:
            result[key] -= end*factor
    return result


def work(body, elastic, h, reduction=None, *, extra_z_Pa=0):
    """Four-dimensional Legendre expansion with time as the last axis."""
    stress = [[defaultdict(int) for _ in range(3)] for _ in range(3)]
    axial = body[0].copy()
    for i in (1, 2):
        profile = {}
        rest = body[i].copy()
        for key, value in body[i].items():
            if key[i] == 0:
                k = shifted(key, i, 2)
                profile[key], profile[k] = value, -value
                rest.pop(key)
                rest[k] = rest.get(k, 0)+value
        stress[i][i] = primitive(rest, i, -1)
        shear = primitive(profile, 0, 1)
        stress[0][i], stress[i][0] = shear, shear.copy()
        for key, value in gradient(shear, i):
            axial[key] = axial.get(key, 0)+value
    stress[0][0] = primitive(axial, 0, 1)
    for i, j in product(range(3), repeat=2):
        for key, value in gradient(elastic[i], j):
            value *= 480000
            stress[i][j][key] -= value
            stress[j][i][key] -= value
            if i == j:
                for k in range(3):
                    stress[k][k][key] -= value
    # A positive zz addition increases stiffness. Keep the isotropic
    # complementary norm as a majorant, but use the actual trial stress.
    if type(extra_z_Pa) is not int or extra_z_Pa < 0:
        raise ValueError("require nonnegative integer z reinforcement")
    if extra_z_Pa:
        for key, value in gradient(elastic[2], 2):
            stress[2][2][key] -= extra_z_Pa*value
    trace = defaultdict(int)
    square = defaultdict(int)
    for i, j in product(range(3), repeat=2):
        for key, value in stress[i][j].items():
            square[key] += value*value
            if i == j:
                trace[key] += value
    value = sum((5*v-trace[k]**2)/Q(prod(2*d+1 for d in k)) for k, v in square.items())
    if reduction is not None:
        value -= reduction(stress)
    if value < 0:
        raise ArithmeticError("negative complementary work")
    return h*value/(500*5*960000)


def build(p, h, step, displacement, left, right, *, drive=pulse, axes=(0, 2)):
    body = [defaultdict(int) for _ in range(3)]
    elastic = [defaultdict(int) for _ in range(3)]
    for i, a, b in zip(axes, drive(step*h), drive((step+1)*h), strict=True):
        body[i][0, 0, 0, 0] = -600*(a+b)
        body[i][0, 0, 0, 1] = -600*(b-a)
    indices = product(range(3), range(2*p), range(p+1), range(p+1))
    for k, (i, x, y, z) in enumerate(indices):
        v, w = (left[k]+right[k])/2, (right[k]-left[k])/2
        u = displacement[k]
        displacement[k] += h*v
        force = (-1200*(2*w/h+20*v), -24000*w)
        strain = (u+h*(v-w/3)/2+v/10000, h*v/2+w/10000, h*w/6)
        for j in (x, x+1):
            for t, value in enumerate(force):
                body[i][j, y, z, t] += value
            for t, value in enumerate(strain):
                elastic[i][j, y, z, t] += value
    return body, elastic


def readout(p):
    y = patch_rational(p, Q(2, 5), Q(4, 5))
    z = patch_rational(p, Q(0), Q(2, 5))
    return [2*a*b for _, a, b in product(range(2*p), y, z)]


def lag_gain_squared(z):
    """Squared impulse norm (1/s) at squared frequency 200000 z for the fixed lag."""
    if z <= 0:
        raise ValueError("positive scaled squared frequency required")
    return 5000*z*(11+z)/((1+z)*(11+51*z))


def lag_radius(compliance, energy, *, mixed=False):
    """Uniform gain bound for 20/s and 0.1 ms Rayleigh damping, 5 ms lag."""
    # G(1+z)(11+51z)-5000 z(11+z) is positive for every z:
    # positive leading coefficient and negative discriminant.
    gain = 526
    if gain*51 <= 5000 or (62*gain-55000)**2 >= 4*(51*gain-5000)*11*gain:
        raise ArithmeticError("invalid impulse norm bound")
    # Body-force sharing replaces x by x+alpha/beta in the dual norm.
    # The squared impulse norm then becomes 5000*(11+z)/(11+51*z).
    return sqrt_up((5000 if mixed else gain)*compliance*energy)


def lag(h, bounds, u, v, acceleration):
    tau = Q(1, 200)
    x = h/tau
    if not 0 < x <= 1:
        raise ValueError("lag step must be in (0,tau]")
    # Alternating series encloses the decay. Round the propagated lag outward.
    term = total = Q(1)
    for k in range(1, 19):
        term *= -x/k
        total += term
    decay = (total-term, total)
    initial = u-tau*v+tau**2*acceleration
    final = initial+h*(v-tau*acceleration)+h*h*acceleration/2
    values = [final+(b-initial)*d for b, d in product(bounds, decay)]
    scale = 10**30
    updated = Q(floor(min(values)*scale), scale), Q(ceil(max(values)*scale), scale)
    integral = h*(u+h*v/2+h*h*acceleration/6)
    return updated, tuple(integral-tau*(b-a) for a, b in zip(bounds, reversed(updated)))


def study(p=2, steps=1, tiles=2, count=4, scale=10**14, *, airy=0, average=False, coupled=False, mass_order=0):
    if type(scale) is not int or scale < 1:
        raise ValueError("positive velocity scale required")
    _, _, _, _, velocity = trial(p, steps)
    if type(airy) is not int or airy < 0:
        raise ValueError("nonnegative Airy order required")
    if (coupled or mass_order) and not airy:
        raise ValueError("coupled stress potentials require positive Airy order")
    subtract = reduction(airy, 4 if average else 3, coupled=coupled, mass_order=mass_order) if airy else None
    windows = {}
    if average:
        for end, width in ((9, 7), (30, 21)):
            windows[end*steps] = dict(filters=[Average(width*steps) for _ in range(6)],
                                      energy=Q(0), state=(Q(0), Q(0)), history=[])
    upper = Q(solve(tiles, count)["upper_m_N"])
    h = Q(1, 1000*steps)
    u = [Q(0)]*len(velocity)
    left = u.copy()
    accumulated = Q(0)
    patch = readout(p)

    def project(values):
        return sum(a*b for a, b in zip(patch, values[-len(patch):], strict=True))

    state = area = (Q(0), Q(0))
    error_state = state
    error_area = raw_area = Q(0)
    rows = []
    for i in range(30*steps):
        right = [Q(round(float(x)*scale), scale) for x in velocity[:, i+1]]
        v = project(left)
        state, interval = lag(h, state, project(u), v, (project(right)-v)/h)
        if i >= 2*steps:
            area = tuple(a+b for a, b in zip(area, interval))
        body, elastic = build(p, h, i, u, left, right)
        accumulated += work(body, elastic, h, subtract)
        for end, record in windows.items():
            if i >= end:
                continue
            averaged = [f.push(x) for f, x in zip(record["filters"], body+elastic, strict=True)]
            record["history"].append(work(averaged[:3], averaged[3:], h, subtract))
            record["energy"] += record["history"][-1]
            limit = sqrt_up(upper*record["energy"]*5000)
            record["state"], _ = lag(h, record["state"], limit, Q(0), Q(0))
        # The cumulative work envelope is nondecreasing. Each right value
        # dominates the exact displacement error through the whole step.
        bound = sqrt_up(upper*accumulated*5000)
        error_state, window = lag(h, error_state, bound, Q(0), Q(0))
        if i >= 2*steps:
            error_area += window[1]
            raw_area += h*bound
        left = right
        if i+1 in (9*steps, 30*steps):
            duration = Q(7 if not rows else 21, 1000)
            exposure = [x/duration for x in area]
            enclosure = [exposure[0]-bound, exposure[1]+bound]
            # Unit positive lag of a nondecreasing envelope never exceeds
            # that envelope. Retain this independent fallback for roundoff.
            filtered = min(error_area, raw_area)/duration
            local = [exposure[0]-filtered, exposure[1]+filtered]
            rows.append(dict(filtered_m=str(filtered), unfiltered_m=str(raw_area/duration),
                             filtered_enclosure_m=list(map(str, local)),
                             approximate_filtered_m=float(filtered),
                             trial_m=list(map(str, exposure)), enclosure_m=list(map(str, enclosure)),
                             approximate_trial_m=float(exposure[0]), end_s=str((i+1)*h), work_J_s=str(accumulated),
                             bound_m=str(bound), approximate_m=float(bound)))
            if average:
                record = windows[i+1]
                averaged_bound = record["state"][1]
                impulse = lag_radius(upper, record["energy"], mixed=bool(mass_order))
                weighted = compare([upper], record["history"], h, mixed=bool(mass_order))
                winner = min(weighted, key=lambda r: Q(r["weighted_work_J_s"])*r["gain_per_s"])
                best = min(filtered, averaged_bound, impulse, Q(winner["radius_m"][0]))
                rows[-1].update(weighted=weighted, selected_rate_per_s=winner["rate_per_s"],
                                averaged_work_J_s=str(record["energy"]),
                                impulse_radius_m=str(impulse), approximate_impulse_m=float(impulse),
                                averaged_bound_m=str(averaged_bound),
                                approximate_averaged_m=float(averaged_bound),
                                best_enclosure_m=[str(exposure[0]-best), str(exposure[1]+best)])
            area = (Q(0), Q(0))
            error_area = raw_area = Q(0)
    return dict(p=p, steps=steps, airy=airy, coupled=coupled, mass_order=mass_order, tiles=tiles, count=count, scale=scale,
                compliance_m_N=str(upper), rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key, default in (("p", 2), ("steps", 1), ("tiles", 2), ("count", 4), ("scale", 10**14)):
        parser.add_argument("--"+key, type=int, default=default)
    parser.add_argument("--airy", type=int, default=0)
    parser.add_argument("--mass-order", type=int, default=0)
    parser.add_argument("--coupled", action="store_true")
    parser.add_argument("--average", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))

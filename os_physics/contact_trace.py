"""Trace one material spring across a moving triangulated counterface."""
import math

import numpy as np

from .contact_partner import _partition
from .shear_ramp import advance, _on_disk, loss as ramp_loss
from .surface_contact import _release, _release_exit


def _project(s, cap):
    norm = math.hypot(*s)
    return np.asarray(_on_disk(s/norm, cap)) if norm > cap else s


def _store(shear, cap, stiffness, changes, leg, fraction):
    """Store an admissible floating sample even when hypot rounds down to cap."""
    from fractions import Fraction as Q

    def squared(s):
        return sum(Q(float(x))**2 for x in s)

    def outside(s):
        return squared(s) > Q(float(cap))**2

    if not outside(shear):
        return shear
    # Projection already ran. Only repair the rounding of its result.
    if math.hypot(*shear) > cap:
        raise ArithmeticError("unprojected shear before storage")
    value = shear.copy()
    for _ in range(4):
        i = int(np.argmax(abs(value)))
        value[i] = math.nextafter(value[i], 0.)
        if not outside(value):
            removed = (squared(shear)-squared(value))/(2*Q(float(stiffness)))
            changes.append(dict(removed_storage_J_m2=float(removed), leg=leg, fraction=float(fraction), cap_Pa=float(cap),
                                raw_Pa=shear.tolist(), stored_Pa=value.tolist()))
            return value
    raise ArithmeticError("unresolved disk rounding")


def _envelope(bary, left, right):
    """Centre and allocation radius under exact projected affine motion.

    Each area and the total area are quadratic. The three Bernstein
    coefficient ratios enclose every barycentric coordinate if the
    denominator coefficients are positive. Otherwise bisect the interval.
    """
    def controls(a, b, depth):
        value = bary @ [1., a, a*a]
        inner = value+(.5*(b-a))*(bary[:, 1]+2*a*bary[:, 2])
        coeff = np.array([value, inner, bary @ [1., b, b*b]])
        area = coeff.sum(axis=1)
        if np.all(area > 0.):
            yield coeff/area[:, None]
        elif depth == 0:
            raise ArithmeticError("unresolved rational shape denominator")
        else:
            mid = .5*(a+b)
            yield from controls(a, mid, depth-1)
            yield from controls(mid, b, depth-1)

    candidates = np.vstack(list(controls(left, right, 12)))
    centre = (candidates[0]+candidates[-1])/2
    centre = np.maximum(0., centre)
    centre /= centre.sum()
    # Intersect each scalar interval with the simplex coordinate range.
    lo = np.maximum(0., candidates.min(axis=0))
    hi = np.minimum(1., candidates.max(axis=0))
    return centre, np.maximum(abs(centre-lo), abs(hi-centre))


def _latest(u, v, lower, upper):
    """Latest work time under two constant flow bounds and cap u to v."""
    if not 0. < lower <= upper:
        return 1.
    if lower == upper:
        return (u+2*v)/(3*(u+v))
    ratio = float(lower/upper)
    lo, hi = 0., 1.
    for _ in range(54):
        t = (lo+hi)*.5
        cap = (1-t)*u+t*v
        if (1-t)**2*(2*v+cap) > ratio*t*t*(2*u+cap):
            lo = t
        else:
            hi = t
    return hi


def _flows(a, b, start, end, change, onset):
    """Enclose sliding flow on the active part of an affine chord."""
    slope = b-a
    peak = math.hypot(*change)-slope
    if not a:
        return peak, peak
    if not b:
        return 0., peak
    initial = (start+onset*change)/((1-onset)*a+onset*b)
    lower = float(change @ initial)-slope
    upper = float(change @ (end/b))-slope
    return lower, upper


def _direction_floor(a, b, start, change, onset):
    """Earliest slip and lower bound on g/(|change|-slope)."""
    length = math.hypot(*change)
    peak = length-(b-a)
    if not peak > 0.:
        return 0., 0.
    if not a:
        return 0., 1.
    if not b:
        remaining, normal = _release_exit(start, change, a)
        if normal is None:
            return 0., 0.
        onset = 1-remaining
    else:
        normal = start+onset*change
    if not length:
        return onset, 1.
    size = math.hypot(*normal)
    if not size:
        return onset, 0.
    # Unit direction distance avoids subtracting nearly identical
    # endpoint rates or using a rounded final traction as an upper bound.
    diff = change/length-normal/size
    return onset, max(0., 1.-.5*(diff @ diff)*length/peak)


def _weighted_envelope(bary, left, right, a, b, chord_width, max_flow, stiffness, work,
                       flow_range=None, direction=None):
    """Mean projected barycentrics under a Coulomb chord's slip-work measure."""
    # In normalized piece time v in [0,1] work density is proportional
    # to C(v) g(v), with affine cap C and nonnegative nondecreasing
    # g = change.direction - cap_slope after slip, zero before.
    scale = max(a, b)
    if not scale or not work > 0 or not max_flow > 0:
        return None
    u, v = a/scale, b/scale
    lo = (u+2*v)/(3*(u+v))
    # For fixed mass, g <= max_flow packs work furthest to the right
    # when it saturates on a terminal interval and vanishes elsewhere.
    ratio = work*stiffness/(.5*(u+v)*scale*chord_width*max_flow)
    if not 0 < ratio <= 1:
        hi = 1.
    else:
        length = ratio*(u+v)/(v+math.sqrt((1-ratio)*v*v+ratio*u*u))
        start = (1-length)*v+length*u
        hi = max(lo, 1-length*(v+2*start)/(3*(v+start)))

    # Bound the rational departure from the endpoint chord. Elevate
    # N to degree three, subtract the product of linear L and quadratic
    # D, then enclose the residual divided by the positive denominator.
    N0 = bary @ [1., left, left*left]
    N1 = N0+.5*(right-left)*(bary[:, 1]+2*left*bary[:, 2])
    N2 = bary @ [1., right, right*right]
    d0, d1, d2 = N0.sum(), N1.sum(), N2.sum()
    if min(d0, d1, d2) <= 0.:
        return None
    L, R = N0/d0, N2/d2
    E1 = N0+2*N1-R*d0-2*L*d1
    E2 = 2*N1+N2-2*R*d1-L*d2
    error = np.maximum(abs(E1), abs(E2))/(3*min(d0, d1, d2))

    def box(stop, begin=lo):
        centre = L+(R-L)*(.5*(begin+stop))
        width = abs(R-L)*(.5*(stop-begin))+error
        return dict(time=[float(begin), float(stop)], centre=centre.tolist(), radius=width.tolist())

    # Cap weighting alone gives a feasible chord representative even
    # if a computed mass above saturation forces the loose time bound.
    chord = L+(R-L)*lo
    result = dict(box(hi), cap_chord=chord.tolist(), over_capacity=bool(ratio > 1),
                  excess_fraction=float(1-1/ratio) if ratio > 1 else 0.)
    if flow_range is not None:
        stop = _latest(float(u), float(v), *flow_range)
        result["flow_bound"] = box(max(lo, min(hi, stop)))
    if direction is not None:
        prefix, floor = direction
        if 0. <= prefix < 1.:
            first = (1-prefix)*u+prefix*v
            early = prefix+(1-prefix)*(first+2*v)/(3*(first+v))
            late = prefix+(1-prefix)*_latest(float(first), float(v), floor, 1.)
            result["direction_bound"] = box(max(early, late), early)
    return result


def _split_loss(t0, t1, total, bins, shear, a, b, change, k):
    """Cumulative sliding work at interior bin cuts of one chord."""
    i = min(math.floor(t0*bins), bins-1)
    past = left = 0.
    while (i+1)/bins < t1:
        z = ((i+1)/bins-t0)/(t1-t0)
        if a == 0.:
            value = total*z*z
        else:
            c = a*(1-z)+b*z
            value = ramp_loss(shear, change*z, a, c, k)
        if value < past-1e-9*total or value > total*(1+1e-9):
            raise ArithmeticError("nonmonotone cumulative sliding work")
        value = min(total, max(past, value))
        yield i, value-past, left, z, past, value
        past, left = value, z
        i += 1
    yield i, total-past, left, 1., past, total


def trace(reference_yz_m, faces, platen_xyz_m, point_xyz_m, original_yz_m,
          kn_Pa_m, kt_Pa_m, mu, *, reentry, steps=1, work=True, last_bins=None,
          projected=False, allocation_pieces=False, work_moments=False,
          chord_inputs=False, disk_storage=False, record_strokes=False):
    """Replay affine vertex steps, using the shoe reference area for stresses.

    The platen chart must be injective throughout. Start from the projected
    reference mismatch if initially covered. On reentry either reset or
    restore the last stress clipped to the current disk. Do not charge edge
    storage changes to friction. Split each active span into 2*steps chords.
    With projected bins request allocation_pieces to keep the separate
    last-leg work measures and their barycentric envelopes before summing.
    work_moments optionally bounds mean piece time (normalized within
    the piece) and mean barycentrics, without changing the allocation.
    Set chord_inputs to retain the raw affine trial and barycentric
    numerator coefficients in ascending powers of leg fraction.
    disk_storage checks the exact disk before passing each stress onward
    and records any inward rounding of a projected floating endpoint.
    record_strokes includes all active chords, even those with no reported loss.
    """
    if type(record_strokes) is not bool:
        raise ValueError("record_strokes must be boolean")
    strokes = []
    if type(disk_storage) is not bool:
        raise ValueError("disk_storage must be boolean")
    changes = []
    if type(chord_inputs) is not bool or (chord_inputs and not work_moments):
        raise ValueError("chord inputs require work moments")
    if type(work_moments) is not bool or (work_moments and not allocation_pieces):
        raise ValueError("work moments require allocation pieces")
    if type(allocation_pieces) is not bool or (allocation_pieces and not projected):
        raise ValueError("allocation pieces require projected binning")
    if allocation_pieces:
        records = []
    if type(projected) is not bool or (projected and last_bins is None):
        raise ValueError("projected allocation requires time bins")
    if last_bins is not None and (type(last_bins) is not int or last_bins < 1 or not work):
        raise ValueError("positive bin count and work enabled required")
    yz, x, q, origin = [np.asarray(a, float) for a in
                        (reference_yz_m, platen_xyz_m, point_xyz_m, original_yz_m)]
    ids = np.asarray(faces)
    if (x.ndim != 3 or len(x) < 2 or yz.shape != (x.shape[1], 2)
            or q.shape != (len(x), 3) or origin.shape != (2,)
            or not np.isfinite(yz).all() or not np.isfinite(origin).all()
            or type(steps) is not int or steps < 1 or type(work) is not bool
            or reentry not in ("reset", "carried")
            or not all(0 < v < math.inf for v in (kn_Pa_m, kt_Pa_m, mu))):
        raise ValueError("matching paths, positive law and steps, reset or carried required")
    spans = []
    for j in range(len(x)-1):
        pieces, data = _partition(x[j:j+2], ids, q[j:j+2], 1.)
        for row in pieces:
            i = row["face"]
            spans.append((j, row, None if i is None else data[i]))
    shear = np.zeros(2)
    loss = np.zeros((len(x)-1, len(yz)))
    slip = np.zeros(len(x)-1)
    edges = []
    if last_bins is not None:
        binned = np.zeros((last_bins, len(yz)))
        moving = np.zeros_like(binned)
        radius = np.zeros_like(binned)
    for index, (j, row, data) in enumerate(spans):
        if data is None:
            continue
        if not row["active"]:
            shear = np.zeros(2)
            continue
        face = ids[row["face"]]
        bary, depth = data
        t = np.linspace(row["start_s"], row["end_s"], 2*steps+1)
        shape = np.column_stack([np.ones_like(t), t, t*t]) @ bary.T
        area = shape.sum(axis=1)
        if area.min() <= 0. or (shape/area[:, None]).min() < -64*np.finfo(float).eps:
            raise ArithmeticError("unresolved chart intersection")
        shape = np.maximum(0., shape)
        shape /= shape.sum(axis=1, keepdims=True)
        cap = mu*kn_Pa_m*np.maximum(0., np.polynomial.polynomial.polyval(t, depth)/area)
        before = spans[index-1][1] if index else None
        after = spans[index+1][1] if index+1 < len(spans) else None
        if before and before["face"] is not None and not before["active"]:
            cap[0] = 0.
        if after and after["face"] is not None and not after["active"]:
            cap[-1] = 0.
        trial = -kt_Pa_m*(shape @ yz[face]-origin)
        if before is None:
            shear = trial[0]
        entering = before and before["face"] is None
        if entering and reentry == "reset":
            shear = np.zeros(2)
        shear = _project(shear, cap[0])
        if disk_storage:
            shear = _store(shear, cap[0], kt_Pa_m, changes, j, t[0])

        def record(kind, fraction):
            edges.append(dict(leg=j, fraction=float(fraction), kind=kind,
                              shear_Pa=shear.tolist(), storage_J_m2=float(shear @ shear/(2*kt_Pa_m))))

        if entering:
            record("entry", t[0])
        for l, (a, b, change) in enumerate(zip(cap, cap[1:], np.diff(trial, axis=0))):
            start = shear
            onset = 0.
            if b == 0.:
                if work:
                    travel, heat = _release(shear, change, a, kt_Pa_m)
                shear = np.zeros(2)
            elif a == 0.:
                shear = _project(change, b)
                travel = max(0., math.hypot(*change)-b)/kt_Pa_m
                heat = .5*b*travel
            else:
                r = advance(shear, change, a, b, kt_Pa_m, work=work)
                shear = np.asarray(r["shear_Pa"])
                if work:
                    travel, heat = r["slip_m"], r["loss_J_m2"]
                    if heat > 0.:
                        onset = r["onset"]
            if record_strokes:
                strokes.append(dict(leg=j, nodes=face.tolist(), bary=bary.tolist(),
                                    fraction=[float(t[l]), float(t[l+1])], initial_Pa=start.tolist(),
                                    change_Pa=change.tolist(), cap_Pa=[float(a), float(b)],
                                    stiffness_Pa_m=float(kt_Pa_m)))
            if disk_storage:
                shear = _store(shear, b, kt_Pa_m, changes, j, t[l+1])
            if work:
                slip[j] += travel
                weight = .5*(shape[l]+shape[l+1])
                loss[j, face] += heat*weight
                if last_bins is not None and j == len(x)-2 and heat > 0.:
                    if work_moments:
                        slip_start, floor = _direction_floor(a, b, start, change, onset)
                    spans_work = _split_loss(t[l], t[l+1], heat, last_bins, start,
                                             a, b, change, kt_Pa_m)
                    for i, part, lo, hi, before_work, after_work in spans_work:
                        binned[i, face] += part*weight
                        # Positive work is a measure on [lo,hi]. For
                        # affine material motion each nodal weight lies
                        # between its endpoint values on that interval.
                        if projected:
                            dt = t[l+1]-t[l]
                            centre, spread = _envelope(bary, t[l]+lo*dt, t[l]+hi*dt)
                            if allocation_pieces and part > 0.:
                                records.append(dict(bin=i, nodes=face.tolist(),
                                                    fraction=[float(t[l]+lo*dt), float(t[l]+hi*dt)],
                                                    work_J_m2=float(part), centre=centre.tolist(),
                                                    radius=spread.tolist()))
                                if work_moments:
                                    active = max(lo, onset)
                                    if chord_inputs:
                                        records[-1]["bary"] = bary.tolist()
                                        records[-1]["chord"] = dict(
                                            cap_Pa=[float(a), float(b)], change_Pa=change.tolist(),
                                            stiffness_Pa_m=float(kt_Pa_m), initial_Pa=start.tolist(),
                                            cumulative_J_m2=[float(before_work), float(after_work)],
                                            interval=[float(lo), float(hi)], onset=float(onset))
                                    mean = None
                                    if active < hi:
                                        mean = _weighted_envelope(
                                            bary, t[l]+active*dt, t[l]+hi*dt,
                                            a*(1-active)+b*active, a*(1-hi)+b*hi, hi-active,
                                            math.hypot(*change)-(b-a), kt_Pa_m, part,
                                            _flows(a, b, start, shear, change, onset),
                                            (max(0., slip_start-active)/(hi-active), floor))
                                    if mean is not None:
                                        # Coordinates use the active subinterval, but
                                        # report time on the original allocation piece.
                                        f = (active-lo)/(hi-lo)
                                        for box in (mean, mean["flow_bound"], mean.get("direction_bound")):
                                            if box is None:
                                                continue
                                            box["time"] = [float(f+(1-f)*z) for z in box["time"]]
                                    records[-1]["mean"] = mean
                        else:
                            mid = (lo+hi)/2
                            centre = (1-mid)*shape[l]+mid*shape[l+1]
                            spread = (hi-lo)/2*abs(shape[l+1]-shape[l])
                        moving[i, face] += part*centre
                        radius[i, face] += part*spread
        if after and after["face"] is None:
            record("exit", t[-1])
    result = dict(edges=edges, shear_Pa=shear.tolist() if spans[-1][2] is not None else None)
    if record_strokes:
        result["strokes"] = strokes
    if disk_storage:
        result["storage_changes"] = changes
    if work:
        result.update(slip_m=slip.tolist(), platen_weights_J_m2=loss.tolist(),
                      loss_J_m2=loss.sum(axis=1).tolist())
    if last_bins is not None:
        result["last_platen_bins_J_m2"] = binned.tolist()
        result["moving_platen_bins_J_m2"] = moving.tolist()
        result["moving_radius_J_m2"] = radius.tolist()
    if allocation_pieces:
        result["allocation_pieces"] = records
    return result

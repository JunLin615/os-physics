"""Independent spatial integration of a prescribed Coulomb endpoint return."""
import numpy as np
import math

from .contact_heat import _positive
from .surface_contact import _interior


def _safe(margins, pressure):
    """Area fraction and pressure integral per unit parent area in affine halfspaces."""
    polygon = np.eye(3)
    for margin in margins:
        values = polygon @ margin
        if np.all(values >= 0):
            continue
        if np.max(values) <= 0:
            return np.zeros(2)
        cut = []
        for i, v in enumerate(values):
            w = values[i-1]
            if (w < 0 < v) or (v < 0 < w):
                part = w/(w-v)
                cut.append((1-part)*polygon[i-1]+part*polygon[i])
            if v >= 0:
                cut.append(polygon[i])
        polygon = np.asarray(cut)
    result = np.zeros(2)
    for j in range(2, len(polygon)):
        tri = polygon[[0, j-1, j]]
        result += abs(np.linalg.det(tri))*np.array([1., tri.mean(axis=0) @ pressure])
    return result


def _fraction(margins):
    """Fraction of a triangle where every affine margin is nonnegative."""
    return _safe(margins, np.zeros(3))[0]


def _stick(trial, cap, axes, radius):
    # The disk is convex in (stress, cap). Vertex feasibility implies
    # stick throughout, including constant fields exactly on the rim.
    if np.all(np.linalg.norm(trial, axis=1) <= cap):
        return 1., 1.
    projection = axes @ trial.T
    return _fraction(radius*cap-projection), _fraction(cap-projection)


def _duffy(order):
    """Average all three apex choices, with weights normalized to unit area."""
    if type(order) is not int or order < 2:
        raise ValueError("Duffy quadrature requires an integer order of at least two")
    x, w = np.polynomial.legendre.leggauss(order)
    u, v = np.meshgrid((x+1)/2, (x+1)/2)
    shape = np.column_stack((1-u.ravel(), (u*(1-v)).ravel(), (u*v).ravel()))
    weights = (u*np.outer(w, w)/6).ravel()
    return np.vstack([np.roll(shape, k, axis=1) for k in range(3)]), np.tile(weights, 3)


def integrate(nodes_m, faces, signed_Pa, trial_Pa, mu, kt_Pa_m, level=0, *, directions=None, history=(),
              release=False, entry=False, ramp=False, work=True, duffy_order=None):
    """P1 signed pressure and two-component trial shear in one planar chart.

    The endpoint loss is the cap times the irreversible increment. The
    trial field must be supplied. With history, supply zero-anchor trial
    fields throughout. Each earlier (signed_Pa, trial_Pa) pair is replayed
    at this step's material coordinates in chronological order. With
    release=True also integrate the last interval's opening loss under
    affine signed pressure and motion, reported separately. With entry=True
    discard pre-closure travel on every replayed segment and integrate the
    growing cap on newly closed points during the final interval. Set ramp=True
    to evolve the direction on continuously closed segments. Set work=False
    to omit losses in equilibrium iterations. At level zero, supply
    duffy_order >= 2 for a symmetrized Gauss rule on each clipped piece.
    """
    x = np.asarray(nodes_m, float)
    ids = np.asarray(faces)
    p = np.asarray(signed_Pa, float)
    trial = np.asarray(trial_Pa, float)
    if (x.ndim != 2 or x.shape[1] != 2 or p.shape != (len(x),) or trial.shape != x.shape
            or not all(np.isfinite(v).all() for v in (x, p, trial))
            or not 0 <= mu < np.inf or not 0 < kt_Pa_m < np.inf
            or type(level) is not int or level < 0):
        raise ValueError("check planar nodes, affine pressure, trial shear, mu, stiffness and level")
    previous = []
    for pressure, stress in history:
        pressure, stress = np.asarray(pressure, float), np.asarray(stress, float)
        if (pressure.shape != p.shape or stress.shape != trial.shape
                or not np.isfinite(pressure).all() or not np.isfinite(stress).all()):
            raise ValueError("history requires finite pressure and trial fields on the same nodes")
        previous.append((pressure, stress))
    from .overlap import _surface
    if (ids.ndim != 2 or ids.shape[1] != 3 or ids.dtype.kind not in "iu"
            or not len(ids) or ids.min() < 0 or ids.max() >= len(x)):
        raise ValueError("supply valid counterclockwise faces")
    _, _, areas = _surface(x, ids, 1)
    if type(work) is not bool or (release and not work):
        raise ValueError("work must be boolean and true for opening loss")
    if type(ramp) is not bool or (ramp and not entry):
        raise ValueError("ramp requires entry=True")
    if type(entry) is not bool:
        raise ValueError("entry must be boolean")
    if type(release) is not bool or (release and not previous):
        raise ValueError("release requires previous pressure and trial fields")
    if directions is not None:
        if previous:
            raise ValueError("stick bounds require an affine trial without history")
        if type(directions) is not int or directions < 3:
            raise ValueError("directions must be an integer of at least three")
        angle = (2*np.pi/directions)*np.arange(directions)
        axes = np.column_stack((np.cos(angle), np.sin(angle)))
        inner = np.cos(np.pi/directions)
        stick_lo = stick_hi = 0.

    def increment(face, N, last, field, initial, final):
        change = N @ (field[face]-last)
        fresh = np.zeros(len(N), dtype=bool)
        if entry and initial is not None:
            before = N @ initial[face]
            after = N @ final[face]
            fresh = (before <= 0) & (after > 0)
            # With affine signed pressure the travel after first touch
            # is proportional to the positive part of this interval.
            ratio = after[fresh]/(after[fresh]-before[fresh])
            change[fresh] *= ratio[:, None]
        return change, fresh

    def turn(returned, projected, change, face, N, initial, bound, dissipation=None):
        from .shear_ramp import advance, _on_disk
        before = mu*np.maximum(0., N @ initial[face])
        for i in np.flatnonzero((before > 0) & (bound > 0)):
            old = returned[i]
            size = math.hypot(*old)
            if size > before[i]:
                old = _on_disk(old/size, before[i])
            step = advance(old, change[i], before[i], bound[i], kt_Pa_m,
                           work=dissipation is not None)
            projected[i] = step["shear_Pa"]
            if dissipation is not None:
                dissipation[i] = kt_Pa_m*step["loss_J_m2"]

    def replay(face, N):
        # Rebuild the anchor at the current quadrature coordinates.
        # Open points reset to the earlier relative displacement.
        initial = None
        returned = last = 0.
        for pressure, field in previous:
            bound = mu*np.maximum(0., N @ pressure[face])
            change, _ = increment(face, N, last, field, initial, pressure)
            old = returned+change
            last = field[face]
            size = np.linalg.norm(old, axis=1)
            scale = np.minimum(size, bound)/np.where(size > 0, size, 1.)
            projected = old*scale[:, None]
            if ramp and initial is not None:
                turn(returned, projected, change, face, N, initial, bound)
            initial = pressure
            returned = projected
        return returned, last, initial

    if duffy_order is None:
        rule = _interior(level)
    elif level:
        raise ValueError("choose subdivision or Duffy quadrature")
    else:
        rule, weights = _duffy(duffy_order)
    force = np.zeros_like(x)
    loss = np.zeros_like(p)
    elastic = active = sliding = limit = 0.
    for face, area in zip(ids, areas):
        for tri in _positive(p[face]):
            N = rule @ tri
            patch = abs(np.linalg.det(tri))*area
            if directions is not None:
                low, high = _stick(tri @ trial[face], mu*np.maximum(0., tri @ p[face]), axes, inner)
                stick_lo += patch*low
                stick_hi += patch*high
            weight = patch/len(N)
            cap = mu*np.maximum(0., N @ p[face])
            returned, last, initial = replay(face, N)
            change, fresh = increment(face, N, last, trial, initial, p)
            stress = returned+change
            radius = np.linalg.norm(stress, axis=1)
            applied = np.minimum(radius, cap)
            stress *= (applied/np.where(radius > 0, radius, 1.))[:, None]
            dissipation = cap*(radius-applied)
            # From zero traction both the trial and cap grow linearly,
            # so sliding work uses half the final cap.
            dissipation[fresh] *= .5
            if ramp and initial is not None:
                turn(returned, stress, change, face, N, initial, cap, dissipation if work else None)
                applied = np.linalg.norm(stress, axis=1)
            if duffy_order is not None:
                mass = patch*weights
                weighted = N.T*mass
                force[face] += weighted @ stress
                if work:
                    loss[face] += (weighted @ dissipation)/kt_Pa_m
                elastic += mass @ (applied**2)/(2*kt_Pa_m)
                active += patch
                sliding += mass @ (radius > cap)
                limit += mass @ cap
                continue
            force[face] += weight*(N.T @ stress)
            if work:
                loss[face] += weight*(N.T @ dissipation)/kt_Pa_m
            elastic += weight*(applied @ applied)/(2*kt_Pa_m)
            active += patch
            sliding += weight*np.count_nonzero(radius > cap)
            limit += weight*cap.sum()
    row = dict(nodal_N=force.tolist(), nodal_loss_J=loss.tolist(),
               force_N=force.sum(axis=0).tolist(), loss_J=float(loss.sum()),
               stored_J=float(elastic), closed_m2=float(active),
               sliding_m2=float(sliding), shear_cap_N=float(limit))
    if directions is not None:
        row.update(directions=directions, stick_inner_m2=float(stick_lo),
                   stick_outer_m2=float(stick_hi),
                   sliding_interval_m2=[float(active-stick_hi), float(active-stick_lo)])
        if not 0 <= stick_lo <= stick_hi <= active:
            row["unresolved"] = "check roundoff in polygon areas"
    if not work:
        del row["loss_J"], row["nodal_loss_J"]
    if release:
        from .surface_contact import _release
        opening = np.zeros_like(p)
        opened = 0.
        start = previous[-1][0]
        for face, area in zip(ids, areas):
            for tri in _positive(start[face]):
                end = tri @ p[face]
                # Include the case of an entire cell ending at zero.
                pieces = [np.eye(3)] if np.all(end <= 0) else _positive(-end)
                for cut in pieces:
                    sub = cut @ tri
                    N = rule @ sub
                    patch = area*abs(np.linalg.det(sub))
                    opened += patch
                    returned, last, _ = replay(face, N)
                    before = np.maximum(0., N @ start[face])
                    after = np.minimum(0., N @ p[face])
                    mask = before > 0
                    part = np.divide(before, before-after, out=np.zeros_like(before), where=mask)
                    delta = part[:, None]*(N @ (trial[face]-last))
                    losses = [_release(s, b, mu*h, kt_Pa_m)[1]
                              for s, b, h in zip(returned, delta, before)]
                    if duffy_order is None:
                        opening[face] += patch/len(N)*(N.T @ losses)
                    else:
                        opening[face] += patch*(N.T @ (weights*losses))
        row.update(opened_m2=float(opened), opening_loss_J=float(opening.sum()),
                   nodal_opening_loss_J=opening.tolist())
    return row


def pair_exposure(nodes_m, faces, signed_Pa, offsets_m, limit_m, directions=32):
    """Audit all sampled offsets on the current positive-pressure region.

    Supply time × node × 2 tangential offsets in a common material chart,
    including open samples and the present offset. Preserve any whole-patch
    violation separately. The polygon bounds exclude floating-point error.
    """
    from .overlap import _surface
    x, ids = np.asarray(nodes_m, float), np.asarray(faces)
    p, paths = np.asarray(signed_Pa, float), np.asarray(offsets_m, float)
    if (x.ndim != 2 or x.shape[1] != 2 or paths.ndim != 3 or paths.shape[1:] != x.shape
            or not len(paths) or p.shape != (len(x),) or not 0 < limit_m < np.inf
            or not all(np.isfinite(v).all() for v in (x, p, paths))
            or type(directions) is not int or directions < 3
            or ids.ndim != 2 or ids.shape[1] != 3 or ids.dtype.kind not in "iu"
            or not len(ids) or ids.min() < 0 or ids.max() >= len(x)):
        raise ValueError("check faces, finite offsets, pressure, limit and directions")
    _, _, areas = _surface(x, ids, 1)
    angle = 2*np.pi*np.arange(directions)/directions
    axes = np.column_stack((np.cos(angle), np.sin(angle)))
    radius = np.cos(np.pi/directions)
    total, lower, upper = np.zeros((3, 2))
    peak = None
    for face, area in zip(ids, areas):
        for tri in _positive(p[face]):
            patch = abs(np.linalg.det(tri))*area
            pressure = np.maximum(0., tri @ p[face])
            whole = patch*np.array([1., pressure.mean()])
            total += whole
            history = tri @ paths[:, face]
            norms = np.linalg.norm(history, axis=2)
            time, corner = np.unravel_index(norms.argmax(), norms.shape)
            if peak is None or norms[time, corner] > peak["offset_m"]:
                peak = dict(offset_m=float(norms[time, corner]), step=int(time),
                            location_m=(tri[corner] @ x[face]).tolist())
            # A convex disk contains an affine image iff it contains all
            # three vertices. Skip fully safe times before clipping.
            unsafe = history[norms.max(axis=1) > limit_m]
            if not len(unsafe):
                continue
            projections = (axes @ unsafe.transpose(0, 2, 1)).reshape(-1, 3)
            lower += whole-patch*_safe(limit_m-projections, pressure)
            upper += whole-patch*_safe(radius*limit_m-projections, pressure)
    maximum = float(np.linalg.norm(paths[:, np.unique(ids)], axis=2).max())
    result = dict(max_offset_m=maximum, exceeded=maximum > limit_m, closed_peak=peak,
                  closed_m2=float(total[0]), compression_N=float(total[1]),
                  exposed_m2=[float(lower[0]), float(upper[0])],
                  exposed_N=[float(lower[1]), float(upper[1])])
    if not np.all((0 <= lower) & (lower <= upper) & (upper <= total)):
        result["unresolved"] = "check roundoff in polygon integrals"
    return result


def shift_interval(offsets_m, limit_m, direction):
    """Feasible constant platen shift along an in-plane axis for frozen offsets.

    Supply time × material node × 2 body-minus-platen offsets. Use all
    patch vertices, including open points. Convexity covers affine spatial
    and temporal interpolation. Rebalance separately after changing loads.
    """
    paths, axis = np.asarray(offsets_m, float), np.asarray(direction, float)
    if (paths.ndim != 3 or not paths.size or paths.shape[-1] != 2
            or not np.isfinite(paths).all() or not 0 < limit_m < math.inf
            or axis.shape != (2,) or not 0 < math.hypot(*axis) < math.inf):
        raise ValueError("finite offsets, positive limit and nonzero in-plane direction required")
    axis = axis/math.hypot(*axis)
    along = paths @ axis
    across = abs(paths @ [-axis[1], axis[0]])

    def witness(values, index):
        t, node = np.unravel_index(index, values.shape)
        return dict(step=int(t), node=int(node), value_m=float(values[t, node]))

    peak = np.hypot(paths[..., 0], paths[..., 1])
    result = dict(axis=axis.tolist(), limit_m=limit_m, peak=witness(peak, peak.argmax()),
                  exceeded=bool(peak.max() > limit_m), interval_m=None)
    if across.max() > limit_m:
        return dict(result, transverse=witness(across, across.argmax()))
    span = limit_m*np.sqrt(((limit_m-across)/limit_m)*(1+across/limit_m))
    lower, upper = along-span, along+span
    result.update(lower=witness(lower, lower.argmax()), upper=witness(upper, upper.argmin()))
    if lower.max() <= upper.min():
        result["interval_m"] = [float(lower.max()), float(upper.min())]
    return result

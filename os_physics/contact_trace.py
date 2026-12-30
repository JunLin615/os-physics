"""Trace one material spring across a moving triangulated counterface."""
import math

import numpy as np

from .contact_partner import _partition
from .shear_ramp import advance, _on_disk, loss as ramp_loss
from .surface_contact import _release


def _project(s, cap):
    norm = math.hypot(*s)
    return np.asarray(_on_disk(s/norm, cap)) if norm > cap else s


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
        yield i, value-past, left, z
        past, left = value, z
        i += 1
    yield i, total-past, left, 1.


def trace(reference_yz_m, faces, platen_xyz_m, point_xyz_m, original_yz_m,
          kn_Pa_m, kt_Pa_m, mu, *, reentry, steps=1, work=True, last_bins=None):
    """Replay affine vertex steps, using the shoe reference area for stresses.

    The platen chart must be injective throughout. Start from the projected
    reference mismatch if initially covered. On reentry either reset or
    restore the last stress clipped to the current disk. Do not charge edge
    storage changes to friction. Split each active span into 2*steps chords.
    """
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

        def record(kind, fraction):
            edges.append(dict(leg=j, fraction=float(fraction), kind=kind,
                              shear_Pa=shear.tolist(), storage_J_m2=float(shear @ shear/(2*kt_Pa_m))))

        if entering:
            record("entry", t[0])
        for l, (a, b, change) in enumerate(zip(cap, cap[1:], np.diff(trial, axis=0))):
            start = shear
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
            if work:
                slip[j] += travel
                weight = .5*(shape[l]+shape[l+1])
                loss[j, face] += heat*weight
                if last_bins is not None and j == len(x)-2 and heat > 0.:
                    for i, part, lo, hi in _split_loss(t[l], t[l+1], heat, last_bins, start,
                                                       a, b, change, kt_Pa_m):
                        binned[i, face] += part*weight
                        # Positive work is a measure on [lo,hi]. For
                        # affine material motion each nodal weight lies
                        # between its endpoint values on that interval.
                        mid = (lo+hi)/2
                        moving[i, face] += part*((1-mid)*shape[l]+mid*shape[l+1])
                        radius[i, face] += part*(hi-lo)/2*abs(shape[l+1]-shape[l])
        if after and after["face"] is None:
            record("exit", t[-1])
    result = dict(edges=edges, shear_Pa=shear.tolist() if spans[-1][2] is not None else None)
    if work:
        result.update(slip_m=slip.tolist(), platen_weights_J_m2=loss.tolist(),
                      loss_J_m2=loss.sum(axis=1).tolist())
    if last_bins is not None:
        result["last_platen_bins_J_m2"] = binned.tolist()
        result["moving_platen_bins_J_m2"] = moving.tolist()
        result["moving_radius_J_m2"] = radius.tolist()
    return result

"""Bound saved thermal loads using actual work segments and first moments."""
import argparse
import json

import numpy as np
from scipy.linalg import block_diag, eigh

from .shoe_partner_face import hat, piece_basis, split_contact, study as faces
from .shoe_partner_moments import moments
from .shoe_partner_path_bound import force_range, full_load, phases
from .shoe_partner_rebalance import assign
from .shoe_partner_return import forward


def chord(first, last, curve, times):
    """Bound a positive measure over time and arbitrary moving vertices.

    first, last are endpoint response arrays (vertex by functional).
    curve bounds absolute second derivatives in unit segment time.
    """
    lo, hi = times
    if not 0 <= lo <= hi <= 1:
        raise ValueError("invalid mean fraction")
    mid = np.clip(.5, lo, hi)
    tail = .5*mid*(1-mid)*curve
    # For each time choose even incompatible extrema at the two ends.
    # E[s(1-s)] <= E[s](1-E[s]) by concavity.
    a, b = first.min(axis=0), last.min(axis=0)
    lower = a+np.minimum(lo*(b-a), hi*(b-a))-tail
    a, b = first.max(axis=0), last.max(axis=0)
    upper = a+np.maximum(lo*(b-a), hi*(b-a))+tail
    return np.column_stack((lower, upper))


def refine(action, modal, z, a, b, times, initial, raw, panels, centre=None, restore=None):
    """Subtract an affine function with known mean before taking extrema."""
    u = np.linspace(0., 1., panels+1)
    e = np.exp((1-a-(b-a)*u[:, None])*z)
    data = ((e[:, None, :]*action).reshape(-1, len(z)) @ modal.T).reshape(
        len(u), len(action), len(modal))
    if centre is not None:
        data -= centre
    # The average chord slope is a valid multiplier for the mean constraint.
    slope = (data[-1]-data[0]).mean(axis=0)
    bound = (np.maximum(e[:-1], e[1:])*np.max(abs(action), axis=0)
             *((b-a)*z/panels)**2) @ abs(modal.T)/8

    def enclose(v, interval, limits):
        local = data-u[:, None, None]*v
        lo = local.min(axis=1)
        hi = local.max(axis=1)
        lower = (np.minimum(lo[:-1], lo[1:])-bound).min(axis=0)
        upper = (np.maximum(hi[:-1], hi[1:])+bound).max(axis=0)
        sl, sh = interval[0]*v, interval[1]*v
        return np.column_stack((np.maximum(limits[:, 0], lower+np.minimum(sl, sh)),
                                np.minimum(limits[:, 1], upper+np.maximum(sl, sh))))

    if centre is not None:
        # Restore the expectation only after bounding the residual.
        return enclose(slope, times, np.tile([-np.inf, np.inf], (len(modal), 1))) + restore
    broad = enclose(0., (0., 1.), enclose(slope, (0., 1.), raw))
    return enclose(slope, times, np.column_stack((
        np.maximum(broad[:, 0], initial[:, 0]), np.minimum(broad[:, 1], initial[:, 1])))), broad


def paired_vectors(piece, energy, plane, plate_plane, weighted):
    ids, weights = piece_basis(piece, plate_plane, weighted)
    plate = np.zeros((len(ids), (plate_plane+1)**2))
    np.put_along_axis(plate, ids, weights*energy, axis=1)
    shoe = piece["shoe_J"]*hat(piece["shoe_yz_m"], plane)
    return np.c_[np.tile(shoe, (len(ids), 1)), plate]


def impulses(pieces, stride, plane, plate_plane, joint=False):
    for index, energy, piece in pieces:
        start, end = np.array(piece["fraction"])*stride-index%stride
        # Check bin identity, retaining any last-bit endpoint excursions.
        if end < start or start < -1e-12 or end > 1+1e-12:
            raise ArithmeticError("piece not in its assigned bin")
        mean = (piece["mean"] or {}).get("direction_bound")
        vectors = paired_vectors(piece, energy, plane, plate_plane, False)
        times = mean["time"] if mean is not None else [0., 1.]
        if joint and mean is not None:
            weighted = paired_vectors(dict(piece, mean=mean), energy, plane, plate_plane, True)
            yield index, start, end, vectors, times, weighted
        else:
            yield index, start, end, vectors, times


def contrasts(bank, loads, records, saves, panels=1, *, time_only=None):
    """Reverse response of every save relative to a uniform cap-chord replay."""
    q, C, ids = bank["source"], bank["C"], bank["ids"]
    stride = len(q)//(saves-1)
    groups = [[] for _ in q]
    for i, *record in records:
        groups[i].append(record)
    future = np.zeros((saves, len(loads), len(C)))
    result = np.zeros((saves, len(loads), 2))
    temporal = np.zeros_like(result)
    unconstrained = np.zeros_like(result)
    for i in reversed(range(len(q))):
        if (i+1) % stride == 0:
            future[(i+1)//stride] = loads
        A = bank["K"].copy()
        A[np.ix_(ids, ids)] += bank["contact"][i]
        rates, U = eigh(A, C)
        z = -rates*bank["dt"]
        modal = future.reshape(-1, len(C)) @ U
        out, raw = [x.reshape(-1, 2) for x in (result, unconstrained)]
        for a, b, vectors, times, *weighted in groups[i]:
            action = vectors @ U[ids]
            left, right = np.exp((1-a)*z), np.exp((1-b)*z)
            first = (action*left) @ modal.T
            last = (action*right) @ modal.T
            curve = (abs(modal) @ (np.max(abs(action), axis=0)
                                    *np.maximum(left, right)*((b-a)*z)**2))
            limits = chord(first, last, curve, times)
            broad = chord(first, last, curve, (0., 1.))
            if panels > 1:
                limits, broad = refine(action, modal, z, a, b, times, limits, broad, panels)
            temporal.reshape(-1, 2)[:] += limits
            if weighted:
                # At fixed time the response is linear in the nodal impulse.
                # Constrain its expectation, leaving arbitrary time-position
                # correlation in the remainder, including at mesh creases.
                mid = np.exp((1-(a+b)/2)*z)
                centre = (action*mid) @ modal.T
                expected = ((weighted[0] @ U[ids])*mid) @ modal.T
                restore = np.column_stack((expected.min(axis=0), expected.max(axis=0)))
                joint = refine(action, modal, z, a, b, times, limits, broad, panels,
                               centre, restore)
                limits[:, 0] = np.maximum(limits[:, 0], joint[:, 0])
                limits[:, 1] = np.minimum(limits[:, 1], joint[:, 1])
            out += limits
            raw += broad
        future = (((modal*np.exp(z)) @ U.T) @ C).reshape(future.shape)
    baseline = forward(**bank)[0][::stride] @ loads.T
    if time_only is not None:
        time_only.extend(temporal-baseline[:, :, None])
    return result-baseline[:, :, None], unconstrained-baseline[:, :, None]


def substeps(pieces, allocation, steps):
    """Use the original integer allocation clock, never a rounded time."""
    if type(steps) is not int or steps < 1 or allocation % steps:
        raise ValueError("contact steps must divide allocation")
    return [(index*steps + (piece["bin"] % allocation)//(allocation//steps), energy, piece)
            for index, energy, piece in pieces]


def study(rows, *, bins=8, allocation=2, plane=2, plate_plane=2, depth=(8, 8), strip_order=6, panels=1,
          joint=False, contact_steps=1):
    if type(panels) is not int or panels < 1:
        raise ValueError("positive integer panels required")
    substeps([], allocation, contact_steps)
    phases(rows)
    thermal, capture = {}, {}
    faces({"path": rows}, thermal_capture=thermal, piece_capture=capture, work_moments=True,
          depth=depth, plane=plane, plate_plane=plate_plane, consistent=True, bins=bins,
          strip_order=strip_order, cuts_m=(1e-5, 2e-5, 3e-5), allocation=allocation)
    pieces = capture["path"]
    bank = thermal["path"]
    bank.pop("history")
    q = bank["source"]
    q[:, -(plate_plane+1)**2:] = assign(pieces, plate_plane, len(q), cap_chord=True)
    mass = np.zeros(len(q))
    for i, energy, p in pieces:
        mass[i] += energy+p["shoe_J"]
    loads = full_load() @ block_diag(moments(depth[0], plane, True)[0],
                                     moments(depth[1], plate_plane, False)[0])
    if contact_steps > 1:
        bank = split_contact(rows, bank, plane, plate_plane, contact_steps)
        pieces = substeps(pieces, allocation, contact_steps)
    stride = len(bank["source"])//(len(rows)-1)
    records = impulses(pieces, stride, plane, plate_plane, joint)
    temporal = []
    bounds, raw = contrasts(bank, loads, records, len(rows), panels, time_only=temporal)
    return dict(contact_steps=contact_steps, joint=joint, time_only_N=[force_range(x) for x in temporal], panels=panels,
                bins=bins, allocation=allocation, pieces=len(pieces),
                mass_gap_J=float(abs(q.sum(axis=1)-mass).max()),
                missing=sum("direction_bound" not in (p["mean"] or {}) for _, _, p in pieces),
                over_capacity=sum(bool((p["mean"] or {}).get("over_capacity")) for _, _, p in pieces),
                changes_N=bounds.tolist(), norm_N=[force_range(x) for x in bounds],
                without_moment_N=[force_range(x) for x in raw])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("history")
    p.add_argument("--contact-steps", type=int, default=1)
    p.add_argument("--joint", action="store_true")
    p.add_argument("--panels", type=int, default=1)
    p.add_argument("--bins", type=int, default=8)
    p.add_argument("--allocation", type=int, default=2)
    args = vars(p.parse_args())
    with open(args.pop("history")) as stream:
        print(json.dumps(study(json.load(stream), **args), allow_nan=False))

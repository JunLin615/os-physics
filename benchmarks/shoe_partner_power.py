"""Continuous power shapes for fixed bin energies, contacts and motion."""
import argparse
import json

import numpy as np
from scipy.linalg import block_diag, eigh
from scipy.special import hyp1f1

from .shoe_partner_face import study as faces
from .shoe_partner_moments import moments
from .shoe_partner_path_bound import full_load, phases
from .shoe_partner_rebalance import assign
from .shoe_partner_return import forward


def support(coefficients, z, cap, panels, *, audit=None):
    """Attained and outer radii relative to uniform power, plus attaining shapes.

    Independent rows of sum c exp(z x), x = remaining fraction of a bin.
    """
    c = np.asarray(coefficients)
    return grouped([(c, z)], cap, panels, audit)


def panels_for(c, z, panels):
    edges = np.linspace(0., 1., panels+1)
    e = np.exp(z[:, None]*edges)
    # Centre each mode separately to cancel the constant mode exactly.
    uniform = hyp1f1(1., 2., z)[:, None]
    nodes = c @ (e-uniform)
    means = c @ (e[:, :-1]*hyp1f1(1., 2., z/panels)[:, None]-uniform)
    # On each panel the exponential chord error is bounded by max |f''| h²/8.
    error = (abs(c)*z**2) @ np.maximum(e[:, :-1], e[:, 1:])/(8*panels**2)
    # Bound the derivative by its own chord on each interval. Resolve
    # extrema at endpoints whenever this enclosure has one sign.
    derivative = (c*z) @ e
    remainder = (abs(c)*abs(z)**3) @ np.maximum(e[:, :-1], e[:, 1:])/(8*panels**2)
    monotone = ((np.minimum(derivative[:, :-1], derivative[:, 1:]) >= remainder)
                | (np.maximum(derivative[:, :-1], derivative[:, 1:]) <= -remainder))
    return nodes[:, :-1], nodes[:, 1:], means, error, monotone, (c @ uniform)


def grouped(pieces, cap, panels, audit=None):
    """One power integral across several equal-duration contact operators."""
    if (type(panels) is not int or panels < 1 or panels % len(pieces) or
            type(cap) not in (float, int) or not np.isfinite(cap) or cap < 1):
        raise ValueError("panels must partition each contact interval and cap must be >= 1")
    n = len(pieces[0][0])
    if cap == 1:
        if audit is not None:
            audit.extend([np.ones(n, bool)]*2)
        return np.zeros((2, n, 2)), np.ones((2, n, panels))
    data = [panels_for(c, z, panels//len(pieces)) for c, z in pieces]
    # Undo local centering, then subtract a single mean across the bin.
    mean = np.mean([r[-1] for r in data], axis=0)
    left, right, means, error, monotone = [
        np.hstack([r[k]+(r[-1]-mean) if k < 3 else r[k] for r in data])
        for k in range(5)]
    # The same impulse vector and heat capacity apply on both sides.
    # At a switch, the state propagator over zero time is identity.
    # Evaluate this shared endpoint once to avoid roundoff gaps.
    right[:, :-1] = left[:, 1:]
    bounds, witnesses = [], []
    for sign in (-1, 1):
        values = sign*means
        order = np.argsort(-values, axis=1)
        density = np.clip(panels-cap*np.arange(panels), 0., cap)
        witness = np.zeros_like(means)
        np.put_along_axis(witness, order, density[None, :], axis=1)
        lower = (witness*values).mean(axis=1)
        # For any threshold t the constrained maximum is at most
        # t + cap * integral (gain-t)+. A threshold at the panel cut
        # works for fractional panels as well as integer fills.
        cut = max(0, int(np.ceil(panels/cap))-1)
        t = values[np.arange(n), order[:, cut]]
        if cut+1 < panels and density[cut] == cap:
            t = sign*left[np.arange(n), np.maximum(order[:, cut], order[:, cut+1])]
            # Nonmonotone rows can have disjoint selected panels.
            t = np.clip(t, values[np.arange(n), order[:, cut+1]],
                        values[np.arange(n), order[:, cut]])
        v, w = sign*left-t[:, None], sign*right-t[:, None]
        a, b = v+error, w+error
        hi, lo = np.maximum(a, b), np.minimum(a, b)
        area = np.maximum(0., (a+b)/2)
        cross = (hi > 0) & (lo < 0)
        area[cross] = .5*hi[cross]**2/(hi[cross]-lo[cross])
        # A panel wholly above the level has an exact excess integral,
        # and one wholly below contributes zero. At a turning panel
        # use both chord bounds to decide whether clipping is needed.
        stretch = np.where(monotone, 0., error)
        above = np.minimum(v, w) >= stretch
        below = np.maximum(v, w) <= -stretch
        area = np.where(above, values-t[:, None], np.where(below, 0., area))
        upper = t+cap*area.mean(axis=1)
        # A threshold separating all filled panels from all empty ones
        # proves attainment. Reuse the primal expression on such rows.
        exact = np.all(((witness == cap) & above) | ((witness == 0) & below), axis=1)
        upper = np.where(exact, lower, upper)
        if audit is not None:
            audit.append(exact)
        bounds.append(np.column_stack((lower, upper)))
        witnesses.append(witness)
    return np.array(bounds), np.array(witnesses)


def envelopes(bank, weights, saves, cap, panels, group=1):
    q = bank["source"]
    if type(group) is not int or group < 1 or saves < 2 or len(q) % ((saves-1)*group):
        raise ValueError("saved legs must contain complete bins")
    stride = len(q)//(saves-1)
    metric = bank["C"]
    if metric.ndim == 1:
        metric = np.diag(metric)
    ids = bank["ids"]
    modes = []
    for g in bank["contact"]:
        A = bank["K"].copy()
        A[np.ix_(ids, ids)] += g
        rates, U = eigh(A, metric)
        modes.append((-bank["dt"]*rates, U))
    result = []
    for j in range(1, saves):
        future = weights
        total = np.zeros((2, len(weights), 2))
        shapes = []
        separated = np.ones(total.shape[:2], bool)
        for end in range(j*stride, 0, -group):
            pieces = []
            charge = q[end-group:end].sum(axis=0)
            for i in range(end-1, end-group-1, -1):
                z, U = modes[i]
                modal = future @ U
                pieces.append((modal*(charge @ U[ids]), z))
                future = ((modal*np.exp(z)) @ U.T) @ metric
            audit = []
            pairs, witness = grouped(pieces, cap, panels, audit)
            separated &= audit
            total += pairs
            shapes.append(witness)
        sign, row = np.unravel_index(total[..., 0].argmax(), total.shape[:2])
        result.append(dict(save=j, component=int(row), sign=2*int(sign)-1,
                           component_attained=bool(separated[sign, row]),
                           global_attained=bool(separated[sign, row] and
                                                total[sign, row, 0] >= total[..., 1].max()),
                           maximum_N=total.max(axis=(0, 1)).tolist(),
                           power_ratios=[v[sign, row, ::-1].tolist() for v in shapes[::-1]]))
    return result


def replay(bank, weights, row, group=1):
    """Run-length encode the maximizing panel trial and propagate by exponentials."""
    q, g, strides = [], [], []
    profiles = np.asarray(row["power_ratios"]).reshape(-1, len(row["power_ratios"][0])//group)
    for i, shape in enumerate(profiles):
        cuts = np.r_[0, np.flatnonzero(np.diff(shape))+1, len(shape)]
        for a, b in zip(cuts, cuts[1:]):
            fraction = (b-a)/len(shape)
            q.append(bank["source"][i]*shape[a]*fraction)
            g.append(bank["contact"][i])
            strides.append(fraction)
    # Independent augmented exponential for each run.
    from scipy.linalg import expm, solve
    C = bank["C"]
    C = np.diag(C) if C.ndim == 1 else C
    ids = bank["ids"]
    n = len(C)
    y = np.r_[np.zeros(n), 1.]
    for energy, contact, width in zip(q, g, strides):
        A = bank["K"].copy()
        A[np.ix_(ids, ids)] += contact
        B = np.zeros((n+1, n+1))
        B[:n, :n] = -bank["dt"]*width*A
        B[ids, -1] = energy
        B[:n] = solve(C, B[:n], assume_a="pos")
        y = expm(B) @ y
    return y[:-1] @ weights.T


def split_contact(rows, bank, plane, plate_plane, group):
    """Refine contact quadrature while preserving coarse bin energy vectors."""
    from .shoe_partner_face import chart
    from .shoe_partner_temperature import clipped

    ref, _ = chart(rows, plane)
    opposite, basis = chart(rows, plate_plane)
    for r in ref:
        r["partner"]["platen_xyz_m"] = basis[:-4, :-4] @ r["partner"]["platen_xyz_m"]
    stride = len(bank["source"])*group//(len(rows)-1)
    contact = [.01*clipped(ref[:j+1], 4, interval=(k/stride, (k+1)/stride),
                           plate_faces=opposite[0]["local_faces"])
               for j in range(1, len(rows)) for k in range(stride)]
    return dict(bank, contact=np.array(contact), dt=bank["dt"]/group,
                source=np.repeat(bank["source"]/group, group, axis=0))


def study(rows, *, bins=8, allocation=2, cap=2., panels=32, depth=(8, 8),
          plane=2, plate_plane=2, strip_order=6, contact_steps=1):
    phases(rows)
    if type(contact_steps) is not int or contact_steps < 1 or panels % contact_steps:
        raise ValueError("positive integer contact steps dividing panels required")
    thermal, pieces = {}, {}
    faces({"path": rows}, thermal_capture=thermal, piece_capture=pieces, work_moments=True,
          depth=depth, plane=plane, plate_plane=plate_plane, consistent=True, bins=bins,
          strip_order=strip_order, cuts_m=(1e-5, 2e-5, 3e-5), allocation=allocation)
    bank = thermal["path"]
    bank.pop("history")
    q = bank["source"]
    q[:, -(plate_plane+1)**2:] = assign(pieces["path"], plate_plane, len(q), cap_chord=True)
    weights = full_load() @ block_diag(moments(depth[0], plane, True)[0],
                                       moments(depth[1], plate_plane, False)[0])
    if contact_steps > 1:
        bank = split_contact(rows, bank, plane, plate_plane, contact_steps)
        q = bank["source"]
    result = envelopes(bank, weights, len(rows), cap, panels, contact_steps)
    baseline = forward(**bank)[0][::len(q)//(len(rows)-1)] @ weights.T
    for row in result:
        delta = replay(bank, weights, row, contact_steps)-baseline[row["save"]]
        row["forward_N"] = float(row["sign"]*delta[row["component"]])
    return dict(cap=cap, panels=panels, contact_steps=contact_steps, bins=bins, allocation=allocation,
                pieces=len(pieces["path"]), saves=result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("history")
    p.add_argument("--contact-steps", type=int, default=1)
    p.add_argument("--cap", type=float, default=2.)
    p.add_argument("--panels", type=int, default=32)
    p.add_argument("--bins", type=int, default=8)
    p.add_argument("--allocation", type=int, default=2)
    args = vars(p.parse_args())
    with open(args.pop("history")) as stream:
        print(json.dumps(study(json.load(stream), **args), allow_nan=False))

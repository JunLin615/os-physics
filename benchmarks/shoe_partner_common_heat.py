"""Replay two-body heat with a single shoe material rule across all bins."""
import argparse
import json
from fractions import Fraction

import numpy as np
from scipy.linalg import expm

from os_physics.contact_trace import trace
from os_physics.surface_contact import _interior
from .shoe_partner_adjoint import support
from .shoe_partner_full import _samples
from .shoe_partner_steps import advance
from .shoe_partner_temperature import clipped, layout


def material(rows, level, partition):
    yz = np.asarray(rows[0]["yz_m"])
    faces = np.asarray(rows[0]["local_faces"])
    rule = _interior(level)
    if partition:
        shoe, plate = [np.array([r["partner"][k] for r in rows])
                       for k in ("shoe_xyz_m", "platen_xyz_m")]
        kn = rows[0]["partner"]["kn_Pa_m"]
        for face, _, N, _, w, _, _ in _samples(yz, faces, shoe, plate, kn, rule, True):
            yield face, N, w
    else:
        for face in faces:
            area = .5*abs(np.linalg.det(yz[face[1:]]-yz[face[0]]))
            for N in rule:
                yield face, N, area/len(rule)


def stripes(row, order, cuts_m=(), axis=0):
    """Fixed material Gauss strips independent of pressures, paths and saves."""
    side = .01
    yz = np.asarray(row["yz_m"])
    faces = np.asarray(row["local_faces"])
    if (not np.array_equal(yz, [[0., 0.], [side, 0.], [0., side], [side, side]])
            or not np.array_equal(faces, [[0, 1, 3], [0, 3, 2]])):
        raise ValueError("expected canonical shoe square and diagonal")
    if type(order) is not int or order < 1 or type(axis) is not int or axis not in (0, 1):
        raise ValueError("positive strip order and axis 0 or 1 required")
    edges = np.array([0., *cuts_m, side])/side
    if edges.ndim != 1 or not np.all(np.diff(edges)>0.):
        raise ValueError("increasing interior material cuts in metres required")
    nodes, weights = np.polynomial.legendre.leggauss(order)
    nodes = (nodes+1)/2
    weights = weights/2
    for a, b in zip(edges[:-1], edges[1:]):
        for outer, wo in zip(a+(b-a)*nodes, weights):
            for inner, wi in zip(nodes, weights):
                for i, width in enumerate((outer, 1-outer)):
                    other = width*inner+(outer if i else 0.)
                    y, z = (other, outer) if axis else (outer, other)
                    j = i^axis
                    N = np.array([1-y, y-z, z] if not j else [1-z, y, z-y])
                    yield faces[j], N, side**2*(b-a)*width*wo*wi


def _first_return(edges):
    """Earliest covered entry after a loaded exit, including possible resets."""
    exited = False
    for event in edges:
        if event["kind"] == "exit":
            exited = True
        elif exited and event["kind"] == "entry":
            return event
    return None


def replay(rows, points, bins, share, order, allocation=1, contrast=False, material_heat=None,
           plate_heat=None, work_moments=False, chord_inputs=False):
    """Paired strokes of one ms each. Hold both displacement paths fixed."""
    if type(allocation) is not int or allocation < 1:
        raise ValueError("positive allocation count required")
    x, y, C, K, ids = layout(rows)
    n = len(C)
    dt = .001/bins
    per_leg = 2*bins//(len(rows)-1)
    yz = np.asarray(rows[0]["yz_m"])
    faces = np.asarray(rows[0]["local_faces"])
    state = rows[-1]["partner"]
    kn, kt = state["kn_Pa_m"], state["kt_Pa_m"]
    reentry = state["resident"]["reentry"]
    shoe, plate = [np.array([r["partner"][key] for r in rows])
                   for key in ("shoe_xyz_m", "platen_xyz_m")]
    old = np.zeros(n)
    operators, history = [], []
    if contrast:
        difference = np.zeros((2*bins, n))
        uncertainty = np.zeros_like(difference)
        returned_area = 0.
    for j in range(1, len(rows)):
        Q = np.zeros((per_leg, n))
        R = np.zeros((per_leg, len(y)))
        for face, N, w in points:
            def deposits(law):
                data = trace(yz, faces, plate[:j+1], N @ shoe[:j+1, face], N @ yz[face],
                             kn, kt, rows[-1]["mu"], reentry=law, projected=True,
                             last_bins=per_leg*allocation,
                             allocation_pieces=plate_heat is not None, work_moments=work_moments,
                             chord_inputs=chord_inputs)
                # Subdivide cumulative work on the same shear chord.
                loss, radius = (np.reshape(data[key], (per_leg, allocation, len(y)))
                                for key in ("moving_platen_bins_J_m2", "moving_radius_J_m2"))
                return data, loss.sum(axis=1), radius

            data, loss, spread = deposits(reentry)
            if plate_heat is not None:
                for piece in data["allocation_pieces"]:
                    index = (j-1)*per_leg+piece["bin"]//allocation
                    if work_moments:
                        piece = dict(piece, shoe_yz_m=(N @ yz[face]).tolist(),
                                     shoe_J=w*share*piece["work_J_m2"])
                    plate_heat.append((index, w*(1-share)*piece["work_J_m2"], piece))
            if material_heat is not None:
                material_heat.append(((j-1)*per_leg, N @ yz[face], w*share*loss.sum(axis=1)))
            Q[:, ids[face]] += w*share*loss.sum(axis=1)[:, None]*N
            Q[:, ids[-len(y):]] += w*(1-share)*loss
            R += w*(1-share)*spread.sum(axis=1)
            if not contrast:
                continue
            event = _first_return(data["edges"])
            if event is None:
                continue
            if j == len(rows)-1:
                returned_area += w
            reset = reentry == "reset"
            _, other, alt = deposits("carried" if reset else "reset")
            change = loss-other if reset else other-loss
            leg = slice((j-1)*per_leg, j*per_leg)
            difference[leg, ids[face]] += w*share*change.sum(axis=1)[:, None]*N
            difference[leg, ids[-len(y):]] += w*(1-share)*change
            # Errors before the first return are shared exactly.
            combined = spread+alt
            if event["leg"] == j-1:
                ends = np.arange(1, per_leg*allocation+1)/(per_leg*allocation)
                combined.reshape(-1, len(y))[ends <= event["fraction"]] = 0.
            uncertainty[leg, ids[-len(y):]] += w*(1-share)*combined.sum(axis=1)
        for k, q in enumerate(Q):
            G = np.zeros_like(K)
            G[np.ix_(ids, ids)] = .01*clipped(rows[:j+1], order,
                                               interval=(k/per_leg, (k+1)/per_leg))
            T, mean = advance(C, K, G, q, dt, old)
            flow = dt*(G @ mean)
            residual = C*(T-old)+dt*(K @ mean)+flow-q
            history.append(dict(end_K=T.tolist(), source_J=q.tolist(), exchange_J=flow.tolist(),
                                residual_J=float(abs(residual).max())))
            # Store radii in thermal node order, including zero shoe radii.
            r = np.zeros(n)
            r[ids[-len(y):]] = R[k]
            history[-1]["source_radius_J"] = r.tolist()
            operators.append(G)
            old = T
    # Reverse through constant-source bins, integrating outgoing flow
    # directly to avoid subtracting nearly equal input and stored energy.
    future = np.zeros(n)
    radius = 0.
    for row, G in zip(reversed(history), reversed(operators), strict=True):
        A = np.zeros((2*n+1,)*2)
        A[:n, :n] = -dt*(K+G)/C[:, None]
        A[:n, n:2*n] = np.diag(1/C)
        A[-1, :n] = dt*G[:len(x)].sum(axis=0)
        E = expm(A)
        response = future @ E[:n]+E[-1]
        gain = response[n:2*n]
        row["shoe_out_per_input"] = gain.tolist()
        radius += support(gain, row["source_radius_J"])
        future = response[:n]
    sources = np.array([r["source_J"] for r in history])
    flow = sum(sum(r["exchange_J"][:len(x)]) for r in history)
    result = dict(history=history, work_J=float(sources.sum()), shoe_out_J=flow,
                  allocation_radius_J=radius,
                  balance_J=float(sources[:, :len(x)].sum()-C[:len(x)] @ old[:len(x)]-flow))
    if contrast:
        D = np.asarray([row["shoe_out_per_input"] for row in history])
        result["reset_minus_carried"] = dict(
            fixed_path_law=reentry, returned_m2=returned_area,
            work_J=float(difference.sum()), shoe_out_J=float((D*difference).sum()),
            allocation_radius_J=sum(support(v, r) for v, r in zip(D, uncertainty, strict=True)))
    return result


def _exchange_change(ref, case):
    """Swap the exchange history on one and the same binned source."""
    delta = radius = source = source_radius = 0.
    for a, b in zip(ref["history"], case["history"], strict=True):
        gain = np.subtract(b["shoe_out_per_input"], a["shoe_out_per_input"])
        delta += float(gain @ a["source_J"])
        radius += support(gain, a["source_radius_J"])
        # Now vary the deposits on the new conductance history.
        v = b["shoe_out_per_input"]
        source += float(np.subtract(b["source_J"], a["source_J"]) @ v)
        source_radius += support(v, a["source_radius_J"])+support(v, b["source_radius_J"])
    return delta, radius, source, source_radius


def shared_support(reference, path):
    """Compare equal-radius error boxes exactly for the represented rows.

    Start all errors at their lower limits. Fill the highest response
    entries first until their sum is zero. This primal construction is
    independent of the weighted-median dual used by support().
    """
    def maximize(row, radii):
        remaining = sum(radii)
        x = [-r for r in radii]
        for i in sorted(range(len(row)), key=row.__getitem__, reverse=True):
            step = min(remaining, 2*radii[i])
            x[i] += step
            remaining -= step
        return sum(v*y for v, y in zip(row, x)), x

    independent = shared = Fraction(0)
    witness = []
    for a, b in zip(reference["history"], path["history"], strict=True):
        r = a["source_radius_J"]
        if not np.array_equal(r, b["source_radius_J"]):
            return None
        radii = [Fraction(float(v)) for v in r]
        u, v = [[Fraction(float(w)) for w in data["shoe_out_per_input"]] for data in (a, b)]
        value, x = maximize([y-z for y, z in zip(v, u)], radii)
        independent += maximize(v, radii)[0]+maximize(u, radii)[0]
        shared += value
        witness.append([float(y) for y in x])
    return dict(strict_reduction=shared < independent, shared_J=float(shared),
                independent_J=float(independent), reduction_J=float(independent-shared),
                shared_error_J=witness)


SHOE_SHARE = .8723134332533325


def compare(paths, rule=None, level=0, bins=4, share=SHOE_SHARE, order=4, allocation=1,
            contrast=False, strip_order=None, cuts_m=(), axis=0, capture=None, plate_capture=None, work_moments=False, chord_inputs=False):
    if strip_order is None and (len(cuts_m) or axis != 0):
        raise ValueError("material cuts and axis require a strip order")
    if strip_order is not None and (rule is not None or level != 0):
        raise ValueError("use strips independently of end partitions and interior levels")
    if (type(contrast) is not bool or not paths or (rule is not None and rule not in paths) or type(level) is not int
            or level < 0 or type(bins) is not int or bins < 1 or not 0. <= share <= 1.
            or type(order) is not int or order < 1
            or any(len(rows) < 3 or len(rows)%2 == 0 or 2*bins%(len(rows)-1)
                   for rows in paths.values())):
        raise ValueError("require matching rule, two equal strokes and integral bins per interval")
    source = next(iter(paths.values())) if rule is None else paths[rule]
    first = source[0]
    for rows in paths.values():
        if any(any(not np.array_equal(r[k], first[k]) for k in ("shape", "yz_m", "local_faces", "nodes", "mu"))
               or any(r["partner"][k] != first["partner"][k] for k in ("kn_Pa_m", "kt_Pa_m"))
               for r in rows) or any(r["partner"]["resident"]["reentry"] !=
                                     source[-1]["partner"]["resident"]["reentry"] for r in rows[1:]):
            raise ValueError("use one material chart, mesh and contact law")
    points = (list(material(source, level, rule is not None)) if strip_order is None
              else list(stripes(first, strip_order, cuts_m, axis)))
    if not np.isclose(sum(p[2] for p in points), 1e-4, atol=0., rtol=1e-10):
        raise ArithmeticError("incomplete shoe rule")
    cases = {}
    for name, rows in paths.items():
        heat = [] if capture is not None else None
        plate_heat = [] if plate_capture is not None else None
        cases[name] = replay(rows, points, bins, share, order, allocation, contrast, heat, plate_heat, work_moments, chord_inputs)
        if plate_capture is not None:
            plate_capture[name] = plate_heat
        if capture is not None:
            capture[name] = heat
    pairs = []
    for i, (name, case) in enumerate(cases.items()):
        for other, ref in list(cases.items())[:i]:
            delta = case["shoe_out_J"]-ref["shoe_out_J"]
            radius = case["allocation_radius_J"]+ref["allocation_radius_J"]
            first, first_r, source_last, source_last_r = _exchange_change(ref, case)
            reverse, last_r, back, source_first_r = _exchange_change(case, ref)
            pairs.append(dict(path=name, reference=other, shoe_out_change_J=delta,
                              exchange_first_J=first, exchange_first_radius_J=first_r,
                              exchange_last_J=-reverse, exchange_last_radius_J=last_r,
                              source_last_J=source_last, source_last_radius_J=source_last_r,
                              source_first_J=-back, source_first_radius_J=source_first_r,
                              closure_J=max(abs(delta-first-source_last), abs(delta+reverse+back)),
                              independent_radius_J=radius, excludes_zero=abs(delta)>radius,
                              shared_support=shared_support(ref, case)))
    options = ({} if strip_order is None else
               dict(strip_order=strip_order, cuts_m=list(cuts_m), axis=axis))
    return dict(**options, rule=rule, level=level, points=len(points), bins=bins, share=share, order=order,
                allocation=allocation, cases=cases, pairs=pairs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths")
    parser.add_argument("--rule")
    parser.add_argument("--strip-order", type=int)
    parser.add_argument("--cuts-m", type=float, nargs="+", default=[])
    parser.add_argument("--axis", type=int, choices=(0, 1), default=0)
    parser.add_argument("--level", type=int, default=0)
    parser.add_argument("--bins", type=int, default=4)
    parser.add_argument("--allocation", type=int, default=1,
                        help="platen allocation intervals per thermal bin")
    parser.add_argument("--contrast", action="store_true",
                        help="compare both edge laws at each fixed motion")
    parser.add_argument("--share", type=float, default=.8723134332533325)
    args = vars(parser.parse_args())
    with open(args.pop("paths"), encoding="utf-8") as stream:
        print(json.dumps(compare(json.load(stream), **args), allow_nan=False))

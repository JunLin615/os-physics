"""Recompute sliding heat sources and equilibrium under full-depth thermal loads."""
import argparse
import json

import numpy as np

from .shoe_partner_feedback import _motion, _fixed_residuals
from .shoe_partner_moments import moments
from .shoe_partner_return import snapshots, forward
from .shoe_partner_face import hat, piece_basis, split_contact, study as faces
from .shoe_partner_depth import spectral


def assign(pieces, plane, bins, *, cap_chord=False):
    """One feasible nodal allocation in each work-weighted convex hull."""
    result = np.zeros((bins, (plane+1)**2))
    yz = np.array([[0., 0.], [.01, 0.], [0., .01], [.01, .01]])
    for index, work, piece in pieces:
        if cap_chord:
            # Follow the cap-weighted endpoint chord, independent of
            # the number of intersections used to describe a polygon.
            mean = piece["mean"]
            coord = np.maximum(0., piece["centre"] if mean is None else mean["cap_chord"])
            point = (coord/coord.sum()) @ yz[piece["nodes"]]
            result[index] += work*hat(point, plane)
            continue
        nodes, weights = piece_basis(piece, plane, weighted=True)
        # Average the candidate basis vectors, not the chart locations.
        # This remains feasible when a crease crosses the box.
        np.add.at(result[index], nodes.ravel(), work*weights.ravel()/len(nodes))
    return result


def pulse(bank, ratios, group=1):
    """Hold each contact matrix, subdivide only the timing of its joules."""
    r = np.asarray(ratios)
    q = bank["source"]
    if (type(group) is not int or group < 1 or r.ndim != 2 or len(r)*group != len(q)
            or not r.shape[1] or r.shape[1] % group or r.dtype.kind not in "iuf"
            or not np.isfinite(r).all() or np.any(r < 0)
            or not np.all(r.astype(float).sum(axis=1) == r.shape[1])):
        raise ValueError("one nonnegative finite unit-mean power profile per bin required")
    # One unit-mean requirement per energy bin. Individual contact
    # intervals may be entirely unpowered or absorb the whole bin.
    r = r.reshape(len(q), -1)
    # Compress only exact repeats while preserving a common time step.
    cuts = np.nonzero(r[:, 1:] != r[:, :-1])[1]+1
    block = np.gcd.reduce(np.r_[cuts, r.shape[1]])
    r = r[:, ::block]
    n = r.shape[1]
    source = (q[:, None, :]*(r[:, :, None]/n)).reshape(-1, q.shape[1])
    return dict(bank, source=source, dt=bank["dt"]/n,
                contact=np.repeat(bank["contact"], n, axis=0))


def segment_snapshots(bank, pieces, settings, saves, steps, summary, *, insulated=False, midpoint=False,
                      deposit_capture=None):
    """One representative pulse per positive work segment, on both bodies."""
    from os_physics.thermal_pulses import advance, advance_insulated
    propagate = advance_insulated if insulated else advance

    n = bank["ns"]
    ids = bank["ids"]
    dt = bank["dt"]
    C = bank["C"]
    if C.ndim == 1:
        C = np.diag(C)
    count = len(bank["contact"])
    stride = count//(saves-1)
    allocation = settings["allocation"]
    if allocation % steps:
        raise ValueError("contact steps must divide allocation")
    times = [[] for _ in range(count)]
    sources = [[] for _ in range(count)]
    yz = np.array([[0., 0.], [.01, 0.], [0., .01], [.01, .01]])
    for index, energy, piece in pieces:
        i = index*steps+(piece["bin"] % allocation)//(allocation//steps)
        left, right = piece["fraction"]
        box = (piece["mean"] or {}).get("direction_bound")
        if box is None:
            raise ValueError("direction moments required for every pulse")
        t = left+(right-left)*(.5 if midpoint else sum(box["time"])/2)
        fraction = t*stride-i%stride
        if not -1e-12 <= fraction <= 1+1e-12:
            raise ArithmeticError("work time outside contact interval")
        times[i].append(dt*np.clip(fraction, 0., 1.))
        coord = np.maximum(0., box["centre"])
        point = (coord/coord.sum()) @ yz[piece["nodes"]]
        q = np.zeros(len(C))
        q[ids] = np.r_[piece["shoe_J"]*hat(piece["shoe_yz_m"], settings["plane"]),
                       energy*hat(point, settings["plate_plane"])]
        sources[i].append(q)
        if deposit_capture is not None:
            deposit_capture.append(dict(step=i, steps=count, offset_s=float(times[i][-1]),
                                        step_s=float(dt), platen_yz_m=point.tolist(),
                                        direction=box, bary=piece.get("bary")))

    states = [np.zeros(len(C))]
    out = residual = shoe = 0.
    deposits = []
    history = []
    for G, offsets, energies in zip(bank["contact"], times, sources, strict=True):
        K = bank["K"].copy()
        K[np.ix_(ids, ids)] += G
        state, integral, error = propagate(C, K, states[-1], dt, offsets, energies)
        states.append(state)
        residual = max(residual, float(abs(error).max()))
        out += float((G @ integral[ids])[ids < n].sum())
        delivered = sum(float(e[:n].sum()) for e in energies)
        shoe += delivered
        deposits.append((delivered, sum(float(e[n:].sum()) for e in energies)))
        if len(deposits) == stride:
            a, b = np.sum(deposits, axis=0)
            sample = dict(shoe_source_J=float(a), platen_source_J=float(b),
                          storage_J=float(C.sum(axis=0) @ state))
            for name, side in (("shoe", ids[ids < n]), ("platen", ids[ids >= n])):
                edge = int(np.sqrt(len(side)))
                corners = state[side[[0, edge-1, -edge, -1]]]
                sample[name+"_mean_K"] = float(corners.mean())
                sample[name+"_change_y_K"] = float(corners @ [-.5, .5, -.5, .5])
            history.append(sample)
            deposits.clear()
    summary["pulse_history"] = history
    summary["shoe_balance_J"] = float(shoe-(C[:n] @ states[-1]).sum())
    return np.array(states[::stride]), C, out, residual, n, None, summary


def weighted_snapshots(rows, settings, *, cap_chord=False, power_ratios=None, contact_steps=1, segment_pulses=False, insulated=False, midpoint=False, capacity_audit=False,
                       deposit_capture=None):
    if (insulated or midpoint or capacity_audit or deposit_capture is not None) and not segment_pulses:
        raise ValueError("insulation, midpoint and capacity audit options require segment pulses")
    thermal, pieces = {}, {}
    case = faces({"path": rows}, thermal_capture=thermal, piece_capture=pieces,
                 work_moments=True, chord_inputs=capacity_audit, **settings)["cases"]["path"]
    bank = thermal["path"]
    bank.pop("history")
    q = bank["source"]
    if segment_pulses:
        if power_ratios is not None or cap_chord:
            raise ValueError("segment pulses replace common pulses and cap chord")
        if contact_steps != 1:
            bank = split_contact(rows, bank, settings["plane"], settings["plate_plane"], contact_steps)
        active = [p["mean"] for _, _, p in pieces["path"]]
        summary = dict(work_J=case["work_J"], pieces=len(active), missing=active.count(None),
                       over_capacity=sum(a["over_capacity"] for a in active if a is not None))
        if capacity_audit:
            from .shoe_segment_capacity import summarize
            summary["capacity_audit"] = summarize(pieces["path"],details=True)
        return segment_snapshots(bank, pieces["path"], settings, len(rows), contact_steps, summary,
                                 insulated=insulated, midpoint=midpoint, deposit_capture=deposit_capture)
    plate = assign(pieces["path"], settings["plate_plane"], len(q), cap_chord=cap_chord)
    m = plate.shape[1]
    delta = plate-q[:, -m:]
    summary = dict(work_J=case["work_J"], reallocation_J=float(abs(delta).sum()/2),
                   bin_defect_J=float(abs(delta.sum(axis=1)).max()))
    if cap_chord:
        active = [p["mean"] for _, _, p in pieces["path"]]
        summary.update(pieces=len(active), missing=active.count(None),
                       over_capacity=sum(a["over_capacity"] for a in active if a is not None))
    q[:, -m:] = plate
    if type(contact_steps) is not int or contact_steps < 1:
        raise ValueError("positive integer contact steps required")
    if contact_steps > 1:
        bank = split_contact(rows, bank, settings["plane"], settings["plate_plane"], contact_steps)
    if power_ratios is not None:
        bank = pulse(bank, power_ratios, contact_steps)
    q = bank["source"]
    gain = spectral(bank["C"], bank["K"], bank["ids"], bank["contact"], bank["dt"], plate_size=m)
    summary["refined_J"] = float((gain*q).sum())
    T, metric, out, residual = forward(**bank)
    stride = len(q)//(len(rows)-1)
    return T[::stride], metric, out, residual, bank["ns"], None, summary


def study(rows, *, depth=(8, 8), plane=2, plate_plane=2, consistent=True,
          bins=4, allocation=1, strip_order=6, cuts_m=(1e-5, 2e-5, 3e-5),
          passes=1, tolerance_N=1e-10, tolerance_K=1e-10, capture=None, weighted=False,
          cap_chord=False, power_ratios=None, contact_steps=1, segment_pulses=False, insulated=False, midpoint=False, capacity_audit=False):
    if type(contact_steps) is not int or contact_steps < 1:
        raise ValueError("positive integer contact steps required")
    if (insulated or midpoint or capacity_audit) and not segment_pulses:
        raise ValueError("insulation, midpoint and capacity audit options require segment pulses")
    if segment_pulses and (not weighted or allocation % contact_steps):
        raise ValueError("weighted replay and contact steps dividing allocation required")
    if type(cap_chord) is not bool or (cap_chord and not weighted):
        raise ValueError("cap chord requires weighted assignment")
    if (power_ratios is not None or contact_steps != 1) and not weighted:
        raise ValueError("power profiles require weighted replay")
    if type(weighted) is not bool:
        raise ValueError("weighted must be boolean")
    if (type(passes) is not int or passes < 1 or not 0 < tolerance_N < np.inf
            or not 0 < tolerance_K < np.inf):
        raise ValueError("positive pass count and positive finite tolerances required")
    phase = 1-abs(np.linspace(-1., 1., len(rows)))
    if (len(rows) not in (3, 5) or any(
            row["rock_rad"] != (2*f-1)*2e-5 or row["platen"]["E_Pa"] != 7e9
            or row["mu"] != .2 for f, row in zip(phase, rows))):
        raise ValueError("use the original, split or corrected rocking benchmark motion")
    rule = rows[-1]["partner"]["resident"]["reentry"]
    settings = dict(depth=depth, plane=plane, plate_plane=plate_plane, consistent=consistent,
                    bins=bins, allocation=allocation, strip_order=strip_order, cuts_m=cuts_m)
    shoe = moments(depth[0], plane, True)[0]
    plate = moments(depth[1], plate_plane, False)[0]

    def heat(path):
        data = (weighted_snapshots(path, settings, cap_chord=cap_chord,
                                   power_ratios=power_ratios, contact_steps=contact_steps,
                                   segment_pulses=segment_pulses, insulated=insulated, midpoint=midpoint,
                                   capacity_audit=capacity_audit)
                if weighted else snapshots(path, settings))
        T, metric, out, residual, n, _, case = data
        keys = ("reallocation_J", "bin_defect_J", "pieces", "missing", "over_capacity",
                "pulse_history", "capacity_audit")
        means = np.column_stack([T[:, :n] @ shoe.T, T[:, n:] @ plate.T])
        return T, means, dict(work_J=case["work_J"], out_J=out, residual_J=residual,
                              **{k: case[k] for k in keys if k in case},
                              storage_error_J=float(T[-1] @ metric.sum(axis=0)-case["work_J"]),
                              **(dict(outflow_defect_J=out-case["shoe_balance_J"]) if segment_pulses
                                 else dict(reverse_difference_J=out-case["refined_J"])))

    def motion(path, means, tolerance):
        return _motion(phase, None, None, path, tolerance, rule, 1e-5, cell_path_K=means)

    def audit(path, means):
        return _fixed_residuals(path, motion(path, means, np.finfo(float).max))

    T, means, baseline = heat(rows)
    baseline["updated_N"] = audit(rows, means)
    history = []
    for _ in range(passes):
        live = motion(rows, means, tolerance_N)
        new, updated, result = heat(live)
        after = audit(live, updated)
        delta = float(abs(new-T).max())
        balanced = delta <= tolerance_K and max(after) <= tolerance_N
        result.update(update_K=delta, mean_update_K=float(abs(updated-means).max()),
                      fixed_temperature_N=[r["residual_N"][-1] for r in live],
                      updated_N=after, iterations=[r["iterations"] for r in live],
                      force_N=[r["force_N"] for r in live],
                      rotation_rad=[r["platen"]["rotation_rad"] for r in live],
                      pair_exceeded=[r["pair_exceeded"] for r in live], balanced=balanced)
        history.append(result)
        if capture is not None:
            capture.append(live)
        rows, T, means = live, new, updated
        if balanced:
            break
    if segment_pulses:
        settings["segment_pulses"] = True
        if insulated:
            settings["insulated"] = True
        if midpoint:
            settings["midpoint"] = True
    if contact_steps != 1:
        settings["contact_steps"] = contact_steps
    if power_ratios is not None:
        settings["power_ratios"] = np.asarray(power_ratios).tolist()
    return dict(inputs=settings, weighted=weighted, cap_chord=cap_chord, reentry=rule,
                tolerance_K=tolerance_K, tolerance_N=tolerance_N,
                baseline=baseline, history=history, converged=balanced)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths")
    parser.add_argument("--path", default="corrected")
    parser.add_argument("--depth", type=int, nargs=2, default=(8, 8))
    parser.add_argument("--plane", type=int, default=2)
    parser.add_argument("--plate-plane", type=int, default=2)
    parser.add_argument("--bins", type=int, default=4)
    parser.add_argument("--strip-order", type=int, default=6)
    parser.add_argument("--passes", type=int, default=1)
    parser.add_argument("--allocation", type=int, default=1)
    parser.add_argument("--lumped", dest="consistent", action="store_false")
    parser.add_argument("--cap-chord", action="store_true")
    parser.add_argument("--segment-pulses", action="store_true")
    parser.add_argument("--capacity-audit", action="store_true")
    parser.add_argument("--insulated", action="store_true")
    parser.add_argument("--midpoint", action="store_true")
    parser.add_argument("--weighted", action="store_true")
    parser.add_argument("--contact-steps", type=int)
    parser.add_argument("--power-witness", help="shoe_partner_power JSON, use final save")
    parser.add_argument("--save", help="new path for the final mechanical history")
    args = vars(parser.parse_args())
    witness = args.pop("power_witness")
    if witness:
        with open(witness, encoding="utf-8") as stream:
            profile = json.load(stream)
        steps = profile.get("contact_steps", 1)
        if args["contact_steps"] is not None and args["contact_steps"] != steps:
            parser.error("match witness contact steps")
        args["contact_steps"] = steps
        if (not args["cap_chord"] or profile["bins"] != args["bins"]
                or profile["allocation"] != args["allocation"]):
            parser.error("match witness bins and allocation and request --weighted --cap-chord")
        args["power_ratios"] = profile["saves"][-1]["power_ratios"]
    if args["contact_steps"] is None:
        args["contact_steps"] = 1
    path = args.pop("save")
    with open(args.pop("paths"), encoding="utf-8") as stream:
        data = json.load(stream)
        name = args.pop("path")
        rows = data if isinstance(data, list) and name == "corrected" else data[name]
    capture = [] if path else None
    result = study(rows, capture=capture, **args)
    if path:
        with open(path, "x", encoding="utf-8") as stream:
            json.dump(capture[-1], stream, allow_nan=False)
    print(json.dumps(result, allow_nan=False))

"""Fixed beam readout on registered contact, base and instrument clocks."""
import argparse
from contextlib import ExitStack
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from . import history_compare as hc, project, ray_monitor
from ._tag_pose import observe


def _base(stack, side, frame, unit):
    pieces, info = hc._chain(stack, [], {}, side)
    if (info["frame"], info["unit"], info["kind"]) != (frame, unit, "point"):
        raise ValueError("check base frame, units and point semantics")
    def valid():
        for p in pieces:
            if p is not None:
                if p[2].shape != (3,):
                    raise ValueError("provide xyz vectors")
                yield p
    return valid(), info


def _contact(stack, path, frame, offset, gap):
    rows, model, start, info, _, _ = hc._source(stack, path, {}, None)
    case = project.loads((Path(path)/"case.json").read_text(encoding="utf8"))["case"]
    if (info["analysis"] != "surface_contact" or info["frame"] != frame
            or model.get("order", 1) != 1 or "bodies" not in case["metadata"]):
        raise ValueError("use a registered imported P1 contact stream")
    surfaces = {(body, group): np.asarray(tris)+report["node_offset"]
                for body, report in case["metadata"]["bodies"].items()
                for group, tris in report["faces"].items()}
    def intervals():
        previous = None
        for i, row in enumerate(rows):
            t = row["time_s"]
            if t != case["thermal"]["times_s"][i+1]:
                raise ValueError("contact clock mismatch")
            fields = {k: np.asarray(row[k]) for k in ("temperature_K", "anchor_m", "shear_Pa")}
            fields["u"] = np.asarray(row["structure"]["displacement_m"])
            if previous is not None and (gap is None or t-last <= gap):
                yield last+offset, t+offset, previous, fields, sum(row["slip_work_J"])
            previous, last = fields, t
    return intervals(), info, np.asarray(model["nodes_m"]), surfaces, case["metadata"]["observations"]


def _overlaps(streams):
    current = [next(s, None) for s in streams]
    while all(x is not None for x in current):
        lo = max(p[0] for p in current)
        hi = min(p[1] for p in current)
        if hi > lo:
            yield lo, hi, *current
        for i, p in enumerate(current):
            if p[1] == hi:
                current[i] = next(streams[i], None)


def _sample(t, contact, shift, spin, pivot):
    a,b,u,v,_ = contact
    f = (t-a)/(b-a)
    fields = {k: (1-f)*u[k]+f*v[k] for k in u}
    R = Rotation.from_rotvec(hc._value(spin, t)).as_matrix()
    d = hc._value(shift, t)+pivot-R@pivot
    return fields, R, d


def _read(times, samples, xyz, surfaces, observations, labels, detector, window):
    def trace(base_only):
        history = []
        for t, (fields, R, d) in zip(times, samples):
            x = xyz if base_only else xyz+fields["u"]
            history.append(dict(time_s=t, temperature_K=fields["temperature_K"],
                                structure=dict(displacement_m=x@R.T+d-xyz)))
        faces = observe(xyz, surfaces, dict(frame=detector["frame"],history=history), observations)
        report = ray_monitor.solve(**detector, **{k:faces[name] for k,name in labels.items()},
            exposures=[dict(near_s=window,far_s=window)])
        return report["exposures"][0], faces

    row, faces = trace(False)
    base, _ = trace(True)
    row["base_reading_rad"] = base["reading_rad"]
    rigid = row["rigid_reading_rad"]
    row["mount_rigid_rad"] = (None if rigid is None or not base["detected"] else
                              (np.asarray(rigid)-base["reading_rad"]).tolist())
    dt = np.diff(times)
    weights = (np.r_[dt,0]+np.r_[0,dt])/(2*sum(dt))
    for key in ("anchor_m", "shear_Pa"):
        row["mean_"+key] = np.tensordot(weights, [s[0][key] for s in samples], axes=1).tolist()
    row["planes"] = {}
    for k, name in labels.items():
        history = faces[name]["history"]
        row["planes"][k] = dict(mean_K=float(weights@[r["area_mean_K"] for r in history]),
            peak_rms_m=max(r["rms_m"] for r in history), end_pose=history[-1])
    return row


def expose(path, *, translation, rotation, detector, windows_s, near, far, pivot_m=(0,0,0),
           offset_s=0., max_gap_s=None, opaque=None):
    """Trace at every common knot and shutter edge. Never bridge missing time."""
    frame = detector["frame"]
    pivot = np.asarray(pivot_m, float)
    if (pivot.shape != (3,) or not np.isfinite(pivot).all() or not detector.get("spot")
            or not windows_s or (max_gap_s is not None and hc._number(max_gap_s)<=0)):
        raise ValueError("check pivot, spot, windows and contact gap")
    labels = dict(near=near, far=far)
    if opaque is not None:
        labels["opaque"] = opaque
    gates = [dict(hc._gate(w), times=[], samples=[], slip_J=0.) for w in windows_s]
    with ExitStack() as stack:
        mount, info, xyz, surfaces, observations = _contact(stack,path,frame,hc._number(offset_s),max_gap_s)
        shift, pos = _base(stack,translation,frame,"m")
        spin, rot = _base(stack,rotation,frame,"rad")
        for a,b,p,q,r in _overlaps([mount,shift,spin]):
            for g in gates:
                lo,hi = max(a,g["start_s"]),min(b,g["end_s"])
                if lo >= hi:
                    continue
                g["gap"] |= g["cursor"] != lo
                g["cursor"] = hi
                g["covered_s"] += hi-lo
                g["slip_J"] += p[4]*(hi-lo)/(p[1]-p[0])
                if not g["gap"]:
                    for t in ([hi] if g["times"] else [lo,hi]):
                        sample = _sample(t,p,q,r,pivot)
                        g["times"].append(t)
                        g["samples"].append(sample)
                    # A zero-duration base reset cannot be joined by interpolation.
                    for stream, index in ((q,0),(r,1)):
                        value = hc._value(stream,lo)
                        if "last" in g and not np.array_equal(value,g["last"][index]):
                            g["gap"] = True
                    g["last"] = [hc._value(x,hi) for x in (q,r)]
    rows = []
    for g, window in zip(gates, windows_s):
        complete = not g["gap"] and g["cursor"] == g["end_s"]
        row = dict(window_s=window,complete=complete,covered_s=g["covered_s"],
                   covered_slip_J=g["slip_J"],reading_rad=None)
        if complete:
            row.update(knots_s=g["times"], **_read(g["times"],g["samples"],xyz,surfaces,
                       observations,labels,detector,window))
        rows.append(row)
    return dict(contact=info,translation=pos,rotation=rot,exposures=rows)


def compare(*, draws, windows_s, detector, limit_rad, target_rad=None, reference_index=None, **settings):
    """Paired discrete risk of exceeding a pointing limit in any common shutter."""
    if reference_index is not None and (target_rad is not None or type(reference_index)!=int
                                        or not 0<=reference_index<len(windows_s)):
        raise ValueError("choose an absolute target or one reference exposure")
    target = np.asarray([0.,0.] if target_rad is None else target_rad,float)
    if (hc._number(limit_rad)<0 or target.shape!=(2,) or not np.isfinite(target).all()
            or not draws or abs(sum(hc._number(d["probability"]) for d in draws)-1)>1e-12):
        raise ValueError("check limit, target and probability sum")
    names = list(draws[0]["designs"])
    if len(names)<2:
        raise ValueError("compare at least two designs")
    rows = []
    risk = {n:np.zeros(2) for n in names}
    for d in draws:
        p = d["probability"]
        if p<0 or set(d["designs"])!=set(names):
            raise ValueError("pair every design with nonnegative weights")
        results = {}
        for name, spec in d["designs"].items():
            result = expose(**settings, **d["base"], **spec, windows_s=windows_s, detector=detector)
            origin = (target if reference_index is None else
                      result["exposures"][reference_index]["reading_rad"])
            observed = []
            for gate in result["exposures"]:
                if origin is not None and gate["reading_rad"] is not None:
                    delta = np.asarray(gate["reading_rad"])-origin
                    gate["delta_rad"] = delta.tolist()
                    observed.append(float(np.linalg.norm(delta)))
                    gate["error_rad"] = observed[-1]
            fail = any(x>limit_rad for x in observed)
            possible = fail or len(observed)<len(windows_s)
            risk[name] += p*np.array([fail,possible])
            results[name] = dict(result,failed=fail,unconfirmed=possible)
        rows.append(dict(probability=p,designs=results))
    return dict(reference_index=reference_index, limit_rad=limit_rad,
                target_rad=target.tolist() if reference_index is None else None,
                draws=rows,risk={n:x.tolist() for n,x in risk.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    print(json.dumps(compare(**project.loads(parser.parse_args().job.read_text(encoding="utf8"))),
                     allow_nan=False))

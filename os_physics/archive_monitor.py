"""Fixed beam readout on registered contact, base and instrument clocks."""
import argparse
from contextlib import ExitStack
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from . import history_compare as hc, project, ray_monitor
from ._tag_pose import observe
from . import _monitor_sources, segment_store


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
    return (intervals(), info, np.asarray(model["nodes_m"]), surfaces, case["metadata"]["observations"]), case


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
    a,b,u,v,_ = contact[:5]
    f = (t-a)/(b-a)
    fields = {k: (1-f)*u[k]+f*v[k] for k in u}
    R = Rotation.from_rotvec(hc._value(spin, t)).as_matrix()
    d = hc._value(shift, t)+pivot-R@pivot
    return fields, R, d


def _endpoint(t, sample, xyz, surfaces, observations, labels, detector):
    fields,R,d = sample
    def trace(x):
        state = dict(time_s=t,temperature_K=fields["temperature_K"],
                     structure=dict(displacement_m=x@R.T+d-xyz))
        faces = observe(xyz,surfaces,dict(frame=detector["frame"],history=[state]),observations)
        subset = {k:faces[name] for k,name in labels.items()}
        return ray_monitor._trace_faces(**subset,**detector),subset

    (actual,rigid),faces = trace(xyz+fields["u"])
    (base,_),_ = trace(xyz+fields.get("base",0))
    def signal(row):
        u,v = row["uv_m"] or [0.,0.]
        current = row["current_A"]
        return [row["captured_W"],row["missed_W"],current,current*u,current*v,row.get("blocked_W",0.)]
    signals = np.array([[signal(trace["samples"][0][side]) for side in ("near","far")]
                        for trace in (actual,rigid,base)])
    planes = {k:f["history"][0] for k,f in faces.items()}
    data = dict(signals=signals,
                temperature=np.array([r["area_mean_K"] for r in planes.values()]))
    for key in ("anchor_m","shear_Pa"):
        if key in fields:
            data[key] = fields[key]
    return data,planes,actual["reference"]


def _accumulate(g, t, endpoint, keep_knots):
    data,planes,reference = endpoint
    if keep_knots:
        g["times"].append(t)
    if "previous" not in g:
        g.update(totals={k:np.zeros_like(v,dtype=float) for k,v in data.items()},
                 correction={k:np.zeros_like(v,dtype=float) for k,v in data.items()},
                 peak={k:0. for k in planes},reference=reference,count=0)
    else:
        for k,v in data.items():
            delta = (v+g["previous"][k])*((t-g["time"])/2)
            adjusted = delta-g["correction"][k]
            old = g["totals"][k]
            new = old+adjusted
            g["correction"][k] = (new-old)-adjusted
            g["totals"][k] = new
    for k,r in planes.items():
        g["peak"][k] = max(g["peak"][k],r["rms_m"])
    g.update(previous=data,time=t,planes=planes,count=g["count"]+1)


def _read(g,baseline):
    bounds = np.array([g["start_s"],g["end_s"]])
    duration = bounds[1]-bounds[0]
    totals = g["totals"]
    def reading(signals):
        planes = {k:ray_monitor._gate(g["reference"][k],bounds,v)
                  for k,v in zip(("near","far"),signals)}
        ok = all(p["status"]=="hit" for p in planes.values())
        angle = None
        if ok:
            diff = np.asarray(planes["far"]["shift_m"])-planes["near"]["shift_m"]
            angle = np.arctan2(diff,baseline).tolist()
        return dict(**planes,detected=ok,reading_rad=angle)
    row,rigid,base = map(reading,totals["signals"])
    def difference(a,b):
        if a["detected"] and b["detected"]:
            return (np.asarray(a["reading_rad"])-b["reading_rad"]).tolist()
    row.update(base_reading_rad=base["reading_rad"],rigid_reading_rad=rigid["reading_rad"],
               shape_contribution_rad=difference(row,rigid),mount_rigid_rad=difference(rigid,base),
               knot_count=g["count"],planes={})
    for key in ("anchor_m","shear_Pa"):
        if key in totals:
            row["mean_"+key] = (totals[key]/duration).tolist()
    for i,(k,r) in enumerate(g["planes"].items()):
        row["planes"][k] = dict(mean_K=float(totals["temperature"][i]/duration),
            peak_rms_m=g["peak"][k],end_pose=dict(r,index=g["count"]-1))
    return row


def _observed(stack, *, current, shift, frame, gates, minimum):
    """Integrate a measured spot, with separate current and centroid clocks."""
    def channel(spec, unit, width):
        stream, info = hc._chain(stack, [], {}, spec)
        if (info["unit"],info["frame"],info["kind"]) != (unit,frame,"point"):
            raise ValueError("check observed signal frame, units and kind")
        def pieces():
            for piece in stream:
                if piece is not None:
                    if piece[2].shape!=(width,) or (width==1 and min(piece[2][0],piece[3][0])<0):
                        raise ValueError("give nonnegative current and two signed shifts")
                    yield piece
        return pieces(),info
    amps, ameta = channel(current,"A",1)
    spot, smeta = channel(shift,"m",2)
    if ameta["site"]!=smeta["site"]:
        raise ValueError("register current and spot at the same site")
    rows = [dict(hc._gate(w), charge_C=0., moment=np.zeros(2)) for w in gates]
    for a,b,i,x in _overlaps([amps,spot]):
        for g in rows:
            lo,hi = max(a,g["start_s"]),min(b,g["end_s"])
            if hi<=lo:
                continue
            g["gap"] |= g["cursor"]!=lo
            g["cursor"] = hi
            g["covered_s"] += hi-lo
            i0,i1 = (float(hc._value(i,t)[0]) for t in (lo,hi))
            x0,x1 = (hc._value(x,t) for t in (lo,hi))
            g["charge_C"] += (hi-lo)*(i0+i1)/2
            g["moment"] += (hi-lo)*((2*i0+i1)*x0+(i0+2*i1)*x1)/6
    for g in rows:
        complete = not g.pop("gap")
        complete &= g.pop("cursor")==g["end_s"]
        charge = g["charge_C"]
        hit = complete and charge>0 and charge>=(g["end_s"]-g["start_s"])*minimum
        moment = g.pop("moment")
        g.update(complete=complete,shift_m=(moment/charge).tolist() if hit else None)
    return dict(current=ameta,shift=smeta),rows


def _check(rows,observed,detector):
    if set(observed)!={"near","far"}:
        raise ValueError("give both registered detector records")
    metadata = {}
    for key,spec in observed.items():
        with ExitStack() as stack:
            metadata[key],samples = _observed(stack,**spec,frame=detector["frame"],
                gates=[g["window_s"] for g in rows],
                minimum=detector["spot"][key].get("minimum_A",0.))
        for g,sample in zip(rows,samples):
            g.setdefault("observed",{})[key] = sample
    errors = []
    for g in rows:
        record = g["observed"]
        near,far = [record[k]["shift_m"] for k in ("near","far")]
        record.update(reading_rad=None,predicted_minus_observed_rad=None)
        if near is not None and far is not None:
            value = np.arctan2(np.asarray(far)-near,detector["baseline_m"])
            record["reading_rad"] = value.tolist()
            if g["reading_rad"] is not None:
                error = np.asarray(g["reading_rad"])-value
                record["predicted_minus_observed_rad"] = error.tolist()
                errors.append(error@error)
    return dict(sources=metadata,paired=len(errors),windows=len(rows),
                rms_rad=float(np.sqrt(np.mean(errors))) if errors else None)


def _tail(gates,dwell):
    """First gate of a passing, contiguous suffix. Keep gaps and missing distinct."""
    for a,b in zip(gates,gates[1:]):
        if a["window_s"][1]>b["window_s"][0]:
            raise ValueError("use ordered nonoverlapping gates for settling")
    def first(allow_missing):
        end = cursor = gates[-1]["window_s"][1]
        start = None
        for g in reversed(gates):
            a,b = g["window_s"]
            if b!=cursor or (g["pass"] is not True and not (allow_missing and g["pass"] is None)):
                break
            cursor = a
            if end-a>=dwell:
                start = a
        return start
    return dict(confirmed_s=first(False),possible_s=first(True),dwell_s=dwell)


def expose(path, *, translation=None, rotation=None, stage=None, partition=None, detector, windows_s, near, far, pivot_m=(0,0,0),
           offset_s=0., max_gap_s=None, opaque=None, observed=None, keep_knots=True, trajectory=False, knot_sink=None, identity_paths=None):
    """Trace at every common knot and shutter edge. Never bridge missing time."""
    if knot_sink is not None and trajectory!="bounds":
        raise ValueError("stream bounded trajectories only")
    frame = detector["frame"]
    pivot = np.asarray(pivot_m, float)
    if (pivot.shape != (3,) or not np.isfinite(pivot).all() or not detector.get("spot")
            or not windows_s or (max_gap_s is not None and hc._number(max_gap_s)<=0)):
        raise ValueError("check pivot, spot, windows and contact gap")
    labels = dict(near=near, far=far)
    if opaque is not None:
        labels["opaque"] = opaque
    gates = [dict(hc._gate(w), times=[], slip_J=0.) for w in windows_s]
    if trajectory:
        span = [min(w[0] for w in windows_s),max(w[1] for w in windows_s)]
        gates.append(dict(hc._gate(span),times=[],slip_J=0.,samples=[],known=[]))
    with ExitStack() as stack:
        if partition is not None:
            if stage is not None or translation is not None or rotation is not None or pivot.any():
                raise ValueError("partition current positions already include base motion")
            reader = _monitor_sources.rebind if "bindings" in partition else _monitor_sources.partition
            source = reader(path,frame,hc._number(offset_s),max_gap_s,**partition)
            pos = rot = dict(source="included")
            def zero():
                yield min(w[0] for w in windows_s),max(w[1] for w in windows_s),np.zeros(3),np.zeros(3)
            shift,spin = zero(),zero()
        else:
            source,case = _contact(stack,path,frame,hc._number(offset_s),max_gap_s)
            if stage is None:
                if translation is None or rotation is None:
                    raise ValueError("give both base clocks or one moving stage")
                shift, pos = _base(stack,translation,frame,"m")
                spin, rot = _base(stack,rotation,frame,"rad")
            else:
                if translation is not None or rotation is not None or pivot.any():
                    raise ValueError("stage supplies both clocks and pivot")
                shift,spin,pivot,pos = _monitor_sources.stage_clock(frame=frame,**stage)
                rot = pos
        mount,info,xyz,surfaces,observations = source
        for a,b,p,q,r in _overlaps([mount,shift,spin]):
            cache = {}
            for g in gates:
                lo,hi = max(a,g["start_s"]),min(b,g["end_s"])
                if lo >= hi:
                    continue
                disconnected = g["cursor"] != lo
                g["gap"] |= disconnected
                g["cursor"] = hi
                g["covered_s"] += hi-lo
                g["slip_J"] += p[4]*(hi-lo)/(p[1]-p[0])
                if not g["gap"] or ("samples" in g and trajectory=="bounds"):
                    # Integrate to the left limit, then start the next
                    # piece at its own right limit. No bridge across a jump.
                    base_jump = (not disconnected and "last" in g and any(
                        not np.array_equal(hc._value(x,lo),old)
                        for x,old in zip((q,r),g["last"])))
                    g["last"] = [hc._value(x,hi) for x in (q,r)]
                    if base_jump and keep_knots:
                        g.setdefault("base_jumps_s",[]).append(lo)
                    reset = disconnected or base_jump
                    if len(p)>5:
                        xyz,surfaces,observations = p[6]
                        reset |= "edit" in g and p[5]!=g["edit"]
                        g["edit"] = p[5]
                    for t in ([hi] if "previous" in g and not reset else [lo,hi]):
                        if t not in cache:
                            cache[t] = _endpoint(t,_sample(t,p,q,r,pivot),xyz,surfaces,
                                                 observations,labels,detector)
                        if reset and len(p)>5 and not disconnected and t==lo and (keep_knots or knot_sink is None):
                            g.setdefault("jumps",[]).append(dict(time_s=t,index=p[5],
                                before_K=g["previous"]["temperature"].tolist(),
                                after_K=cache[t][0]["temperature"].tolist()))
                        _accumulate(g,t,cache[t],keep_knots or ("samples" in g and knot_sink is None))
                        if "samples" in g:
                            # Instantaneous current and first moment over a unit interval.
                            planes = [ray_monitor._gate(g["reference"][k],np.array([0.,1.]),v)
                                      for k,v in zip(("near","far"),cache[t][0]["signals"][0])]
                            angle = None
                            if all(p["status"]=="hit" for p in planes):
                                diff = np.subtract(planes[1]["shift_m"],planes[0]["shift_m"])
                                angle = np.arctan2(diff,detector["baseline_m"]).tolist()
                            if trajectory=="bounds" and "first" not in g and t>g["start_s"]:
                                if knot_sink is None:
                                    g["times"].insert(0,g["start_s"])
                                    g["samples"].append(None)
                                else:
                                    knot_sink(g["start_s"],None,True)
                                g["missing"] = True
                            g.setdefault("first",t)
                            known = ((g["count"]==1 and t==g["start_s"]) or t==g.get("sample_time") or
                                     (not (disconnected and t==lo) and angle is not None
                                      and not g.get("missing")))
                            g["sample_time"] = t
                            g["missing"] = angle is None
                            g["weak"] = g.get("weak",False) or angle is None
                            if knot_sink is not None:
                                knot_sink(t,angle,known)
                            else:
                                if g["samples"]:
                                    g["known"].append(known)
                                g["samples"].append(angle)
    rows = []
    for g, window in zip(gates, windows_s):
        complete = not g["gap"] and g["cursor"] == g["end_s"]
        row = dict(window_s=window,complete=complete,covered_s=g["covered_s"],
                   covered_slip_J=g["slip_J"],reading_rad=None)
        if complete:
            if "base_jumps_s" in g:
                row["base_jumps_s"] = g["base_jumps_s"]
            row.update(_read(g,detector["baseline_m"]))
            if "edit" in g:
                row.update(end_index=g["edit"],edits=g.get("jumps",[]))
            if keep_knots:
                row["knots_s"] = g["times"]
        rows.append(row)
    result = dict(contact=info,translation=pos,rotation=rot,exposures=rows)
    if identity_paths is not None:
        if not isinstance(identity_paths,dict) or not identity_paths:
            raise ValueError("give named physical input paths")
        if partition is not None:
            case = _monitor_sources.partition_inputs(path,info,identity_paths.values())
        witness = {}
        for name,route in identity_paths.items():
            if not isinstance(route,list) or not route:
                raise ValueError("give a nonempty key/index path per physical input")
            value = case
            for key in route:
                if isinstance(value,dict) and isinstance(key,str) and key in value:
                    value = value[key]
                elif isinstance(value,list) and type(key)==int and 0<=key<len(value):
                    value = value[key]
                else:
                    raise ValueError(f"missing physical input {name}")
            if value is None:
                raise ValueError(f"missing physical input {name}")
            witness[name] = dict(path=route,value=value)
        result["identity_inputs"] = witness
    if trajectory:
        g = gates[-1]
        valid = not g["gap"] and g["cursor"]==g["end_s"] and not g.get("weak",False)
        trace = dict(complete=valid)
        if trajectory=="bounds":
            # Explicit null endpoints preserve the requested span even when
            # the clocks have no simultaneous coverage at all.
            absent = "first" not in g
            for t in ([g["start_s"]] if absent else [])+(
                    [g["end_s"]] if g["cursor"]!=g["end_s"] else []):
                if knot_sink is not None:
                    knot_sink(t,None,t==g["start_s"])
                else:
                    if g["samples"]:
                        g["known"].append(False)
                    g["times"].append(t)
                    g["samples"].append(None)
            if knot_sink is None:
                trace.update(known=g["known"],bounded=True)
        if knot_sink is None:
            trace.update(times_s=g["times"],reading_rad=g["samples"])
        result["trajectory"] = trace
    if observed is not None:
        result["validation"] = _check(rows,observed,detector)
    return result


def _design(spec, detector, windows_s, spool=None):
    if spool is not None:
        import hashlib
        from tempfile import NamedTemporaryFile
        if not isinstance(spool,Path) or spec.get("trajectory")!="bounds":
            raise ValueError("disk replay requires trajectory=bounds and an internal directory")
        digest = hashlib.sha256()
        complete = True
        with NamedTemporaryFile(dir=spool,delete=False) as stream:
            def emit(t,value,known):
                nonlocal complete
                complete &= value is not None and known
                line = json.dumps(dict(time_s=t,reading_rad=value,known_from_previous=known),
                                  allow_nan=False).encode()+b"\n"
                stream.write(line)
                digest.update(line)
            result = _read_design(spec,detector,windows_s,emit)
            result["trajectory"] = dict(jsonl=stream.name,sha256=digest.hexdigest(),complete=complete)
        return result
    return _read_design(spec,detector,windows_s,None)


def _read_design(spec,detector,windows_s,sink):
    if "pulse" not in spec:
        options = dict(spec)
        if sink is not None:
            options.update(keep_knots=False)
        return expose(**options,windows_s=windows_s,detector=detector,knot_sink=sink)
    options = dict(spec)
    path = options.pop("pulse")
    observed = options.pop("observed",None)
    if set(options)-{"near","far","opaque","trajectory"}:
        raise ValueError("inertial pulse faces already include the base")
    gates = [dict(near_s=w,far_s=w) for w in windows_s]
    result = segment_store.expose(path,dict(detector,exposures=gates),knot_sink=sink,**options)
    for gate,w in zip(result["exposures"],windows_s,strict=True):
        gate.update(window_s=w,complete=True,covered_s=w[1]-w[0])
    if observed is not None:
        result["validation"] = _check(result["exposures"],observed,detector)
    return result


def compare(*, draws, windows_s, detector, limit_rad, target_rad=None, reference_index=None, dwell_s=None, _spool=None, **settings):
    """Paired discrete risk of exceeding a pointing limit in any common shutter."""
    if reference_index is not None and (target_rad is not None or type(reference_index)!=int
                                        or not 0<=reference_index<len(windows_s)):
        raise ValueError("choose an absolute target or one reference exposure")
    if dwell_s is not None and hc._number(dwell_s)<0:
        raise ValueError("give nonnegative dwell")
    target = np.asarray([0.,0.] if target_rad is None else target_rad,float)
    if (hc._number(limit_rad)<0 or target.shape!=(2,) or not np.isfinite(target).all()
            or not draws or abs(sum(hc._number(d["probability"]) for d in draws)-1)>1e-12):
        raise ValueError("check limit, target and probability sum")
    names = list(draws[0]["designs"])
    if len(names)<2:
        raise ValueError("compare at least two designs")
    rows = []
    risk = {n:np.zeros(2) for n in names}
    identities = set()
    for d in draws:
        if "physical_id" in d:
            key = d["physical_id"]
            if not isinstance(key,str) or not key.strip() or key in identities:
                raise ValueError("identify distinct physical draws")
            identities.add(key)
        p = d["probability"]
        if p<0 or set(d["designs"])!=set(names):
            raise ValueError("pair every design with nonnegative weights")
        results = {}
        for name, spec in d["designs"].items():
            result = _design(dict(**settings, **d.get("base",{}), **spec), detector, windows_s, _spool)
            origin = (target if reference_index is None else
                      result["exposures"][reference_index]["reading_rad"])
            trace = result.get("trajectory")
            if trace and origin is None:
                trace["missing_reference"] = True
            if trace and "jsonl" in trace:
                if origin is not None:
                    trace["origin_rad"] = np.asarray(origin).tolist()
            elif trace and (trace["complete"] or trace.get("bounded")) and origin is not None:
                trace["delta_rad"] = [None if v is None else np.subtract(v,origin).tolist()
                                      for v in trace["reading_rad"]]
            observed = []
            for gate in result["exposures"]:
                gate["pass"] = None
                if origin is not None and gate["reading_rad"] is not None:
                    delta = np.asarray(gate["reading_rad"])-origin
                    gate["delta_rad"] = delta.tolist()
                    observed.append(float(np.linalg.norm(delta)))
                    gate["error_rad"] = observed[-1]
                    gate["pass"] = observed[-1]<=limit_rad
            if dwell_s is not None:
                result["settling"] = _tail(result["exposures"],dwell_s)
            fail = any(x>limit_rad for x in observed)
            possible = fail or len(observed)<len(windows_s)
            risk[name] += p*np.array([fail,possible])
            results[name] = dict(result,failed=fail,unconfirmed=possible)
        rows.append(dict(probability=p,designs=results))
        if "physical_id" in d:
            rows[-1]["physical_id"] = d["physical_id"]
    return dict(reference_index=reference_index, limit_rad=limit_rad,
                target_rad=target.tolist() if reference_index is None else None,
                draws=rows,risk={n:x.tolist() for n,x in risk.items()})


def refinement(*, levels, **study):
    """Propagate paired discretization differences through shutter references and risk."""
    if len(levels)<2:
        raise ValueError("provide at least two discretizations")
    results = {}
    for name,draws in levels.items():
        results[name] = compare(**study,draws=draws)
    pairs = []
    for coarse,fine in zip(list(results),list(results)[1:]):
        a,b = results[coarse],results[fine]
        if a["risk"].keys()!=b["risk"].keys():
            raise ValueError("match designs")
        changes = []
        for left,right in zip(a["draws"],b["draws"],strict=True):
            if (left.get("physical_id")!=right.get("physical_id") or
                    left["probability"]!=right["probability"]):
                raise ValueError("match draw order and weights")
            if any(left["designs"][k].get("identity_inputs")!=right["designs"][k].get("identity_inputs")
                   for k in a["risk"]):
                raise ValueError("match archived physical inputs across levels")
            def change(x,y):
                if "delta_rad" not in x or "delta_rad" not in y:
                    return None
                return dict(change_rad=np.subtract(y["delta_rad"],x["delta_rad"]).tolist(),
                            error_change_rad=y["error_rad"]-x["error_rad"],
                            changed_decision=x["pass"]!=y["pass"])
            changes.append({k:[change(x,y) for x,y in zip(left["designs"][k]["exposures"],
                                                         right["designs"][k]["exposures"],strict=True)]
                            for k in a["risk"]})
        pairs.append(dict(coarse=coarse,fine=fine,changes=changes,
                          risk_change={k:np.subtract(b["risk"][k],a["risk"][k]).tolist()
                                       for k in a["risk"]}))
    return dict(results=results,pairs=pairs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    job = project.loads(parser.parse_args().job.read_text(encoding="utf8"))
    print(json.dumps((refinement if "levels" in job else compare)(**job),
                     allow_nan=False))

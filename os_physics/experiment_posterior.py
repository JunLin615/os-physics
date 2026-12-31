"""Joint discrete archive priors with shared Gaussian discrepancy and new-specimen predictions."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import softmax

from . import project
from .mount_posterior import _summary


def _intervals(times, delta, limit, known=None, passing=False, missing=None, initial=None):
    """Clip every linear segment against the closed two-axis tolerance disk."""
    n = len(delta)
    outside = np.zeros(n)
    tail = np.zeros(n)
    longest = np.zeros(n)
    if initial is not None:
        outside,longest,tail = initial.T.copy()
    for j,dt in enumerate(np.diff(times)):
        a,b = delta[:,j],delta[:,j+1]
        good_a = np.linalg.norm(a,axis=1)<=limit
        good_b = np.linalg.norm(b,axis=1)<=limit
        if missing is not None:
            if missing[j]:
                good_a.fill(passing)
            if missing[j+1]:
                good_b.fill(passing)
        if dt==0:
            tail = np.where(good_a & good_b,tail,0)
            continue
        if known is not None and not known[j]:
            # The open interval is unobserved. Its two endpoints remain known.
            if passing:
                run = np.where(good_a,tail,0)+dt
                longest = np.maximum(longest,run)
                tail = np.where(good_b,run,0)
            else:
                outside += dt
                tail.fill(0.)
            continue
        direction = b-a
        length = np.linalg.norm(direction,axis=1)
        unit = direction/np.where(length,length,1)[:,None]
        centre = -np.sum(unit*a,axis=1)
        distance = abs(unit[:,0]*a[:,1]-unit[:,1]*a[:,0])
        radius = np.sqrt(np.maximum(0,(limit-distance)*(limit+distance)))
        lo = np.where(good_a,0,np.maximum(0,centre-radius))
        hi = np.where(good_b,length,np.minimum(length,centre+radius))
        fraction = np.clip((hi-lo)/np.where(length,length,1),0,1)
        fraction = np.where(good_a&good_b,1,fraction)
        inside = dt*fraction
        outside += dt*(1-fraction)
        run = np.where(good_a,tail,0)+inside
        longest = np.maximum(longest,run)
        tail = np.where(good_b,run,0)
    return np.stack((outside,longest,tail),axis=1)


def _disk_intervals(spec, factors, z, shift, limit, passing):
    """Read one knot at a time. Preserve runs across rows, including jumps."""
    import hashlib

    digest = hashlib.sha256()
    names = spec["factors_rad"]
    if not isinstance(names,list) or len(set(names))!=len(names):
        raise ValueError("declare distinct trajectory factor names")
    columns = [factors.index(name) for name in sorted(names)]
    total = previous = start = None
    from contextlib import ExitStack
    supplied = spec.get("archive_coefficients",{})
    with ExitStack() as stack:
        streams = {key:(stack.enter_context(Path(value["jsonl"]).open("rb")),hashlib.sha256())
                   for key,value in supplied.items() if isinstance(value,dict)}
        rows = stack.enter_context(Path(spec["jsonl"]).open("rb"))
        for index,raw in enumerate(rows):
            digest.update(raw)
            row = project.loads(raw)
            t = row["time_s"]
            known = row.get("known_from_previous",True)
            if spec.get("missing_reference"):
                row["delta_rad"] = None
                if previous is not None:
                    known = t==previous[0]
            elif "origin_rad" in spec:
                reading = row["reading_rad"]
                row["delta_rad"] = None if reading is None else np.subtract(reading,spec["origin_rad"])
            missing = row["delta_rad"] is None
            if "origin_rad" in spec and spec["complete"] and (missing or not known):
                raise ValueError("incomplete archived trace")
            base = np.asarray([0.,0.] if missing else row["delta_rad"],float)
            coeff = row.get("factors_rad",{})
            for key,sequence in supplied.items():
                if key in streams:
                    channel,check = streams[key]
                    line = channel.readline()
                    check.update(line)
                    item = project.loads(line)
                    if item["time_s"]!=t:
                        raise ValueError("match factor times to archive knots")
                    coeff[key] = item["coefficient_rad"]
                elif isinstance(sequence,list) and index<len(sequence):
                    coeff[key] = sequence[index]
                else:
                    raise ValueError("one coefficient pair per archive knot")
            if (type(t) not in (float,int) or not np.isfinite(t) or type(known)!=bool
                    or base.shape!=(2,) or not np.isfinite(base).all() or set(coeff)!=set(names)):
                raise ValueError("invalid trajectory knot")
            value = np.broadcast_to(base,(len(z),2)).copy()
            for k in columns:
                v = np.asarray(coeff[factors[k]],float)
                if v.shape!=(2,) or not np.isfinite(v).all():
                    raise ValueError("give two finite coefficients per factor")
                value += (z[:,k]+shift[k])[:,None]*v
            if previous is None:
                start = t
            else:
                before,old,absent = previous
                if t<before or (t==before and not known) or (t>before and known and (missing or absent)):
                    raise ValueError("check trajectory order, jumps and missing intervals")
                total = _intervals([before,t],np.stack([old,value],axis=1),limit,
                                   [known],passing,[absent,missing],total)
            previous = t,value,missing
        for key,sequence in supplied.items():
            if key in streams:
                channel,check = streams[key]
                if channel.read(1) or check.hexdigest()!=sequence["sha256"]:
                    raise ValueError("check coefficient count and SHA256")
            elif total is None or len(sequence)!=index+1:
                raise ValueError("one coefficient pair per archive knot")
    if total is None or start>=t or digest.hexdigest()!=spec["sha256"]:
        raise ValueError("check trajectory span and SHA256")
    return [start,t],total


def _continuous(request, factors, ids, weights, z, shifts, limit, dwell):
    def evaluate(cases,passing=False):
        if set(cases)!=set(ids):
            raise ValueError("give one trajectory per scenario id")
        metrics = np.zeros((len(z),6))
        span = None
        for name,w,shift in zip(ids,weights,shifts):
            data = cases[name]
            if "jsonl" in data:
                extent,durations = _disk_intervals(data,factors,z,shift,limit,passing)
            else:
                times = np.asarray(data["times_s"],float)
                missing = np.array([v is None for v in data["delta_rad"]],bool)
                values = np.asarray([[0.,0.] if v is None else v for v in data["delta_rad"]],float)
                if (times.ndim!=1 or len(times)<2 or not np.isfinite(times).all()
                        or np.any(np.diff(times)<0) or times[0]>=times[-1] or values.shape!=(len(times),2)
                        or not np.isfinite(values).all()):
                    raise ValueError("require ordered times spanning a positive interval and complete knot pairs")
                delta = np.broadcast_to(values,(len(z),*values.shape)).copy()
                for key,v in data["factors_rad"].items():
                    if not key.strip() or np.shape(v)!=values.shape or not np.isfinite(v).all():
                        raise ValueError("give two coefficients at each trajectory knot")
                    k = factors.index(key)
                    delta += (z[:,k]+shift[k])[:,None,None]*np.asarray(v)
                known = np.asarray(data.get("known",[True]*(len(times)-1)))
                if (known.dtype.kind!="b" or known.shape!=(len(times)-1,)
                        or np.any(~known & (np.diff(times)==0))):
                    raise ValueError("give a boolean per interval and keep both sides of jumps")
                if np.any(known & (np.diff(times)>0) & (missing[1:]|missing[:-1])):
                    raise ValueError("mark both intervals bordering a missing knot unknown")
                durations = _intervals(times,delta,limit,known,passing,missing)
                extent = [times[0],times[-1]]
            if span is None:
                span = extent
            if span!=extent:
                raise ValueError("match trajectory spans")
            metrics[:,:3] += w*durations
            metrics[:,3:] += w*np.column_stack((durations[:,0]>0,durations[:,1:]>=dwell))
        return span,metrics

    def summary(data):
        names = ("outside_s","longest_pass_s","passing_suffix_s","any_failure",
                 "held_anywhere","held_through_end")
        return {name:dict(mean=float(v.mean()),mc_se=float(v.std(ddof=1)/np.sqrt(len(z))))
                for name,v in zip(names,data.T)}

    span,nominal = evaluate(request["scenarios"])
    def incomplete(cases):
        return any((not c.get("complete",False) if "origin_rad" in c else True)
                   if "jsonl" in c else not all(c.get("known",[])) or any(v is None for v in c["delta_rad"])
                   for c in cases.values())

    def limits(cases,initial):
        if not incomplete(cases):
            return initial,initial
        _,other = evaluate(cases,True)
        return np.minimum(initial,other),np.maximum(initial,other)

    low,high = limits(request["scenarios"],nominal)
    out = dict(span_s=span)
    if low is high:
        out["estimates"] = summary(nominal)
    else:
        out["bounds"] = dict(lower=summary(low),upper=summary(high))
    for key in ("comparison","mesh","time"):
        if key not in request:
            continue
        other,paired = evaluate(request[key])
        if other!=span:
            raise ValueError("match comparison span")
        lower,upper = limits(request[key],paired)
        label = key+"_minus_nominal"
        if low is high and lower is upper:
            out[label] = summary(paired-nominal)
        else:
            out[label+"_bounds"] = dict(lower=summary(lower-high),upper=summary(upper-low))
    return out


def _paths(paths, ids, factors, selected, signatures, weights, shifts, gain, A, noise, rows):
    """One conditional latent vector per replica shared across every archive."""
    n, seed = paths["count"], paths["seed"]
    if type(n)!=int or n<2 or type(seed)!=int or seed<0:
        raise ValueError("give at least two replicas and a nonnegative integer seed")
    rng = np.random.default_rng(seed)
    # Conditional simulation by correcting independent prior and noise draws.
    z = rng.standard_normal((n,len(factors)))
    eps = rng.standard_normal((n,len(A))) @ np.linalg.cholesky(noise).T
    z -= (z@A.T+eps)@gain.T

    def estimate(replicas):
        return dict(probability=replicas.mean(axis=0).tolist(),
                    mc_se=(replicas.std(axis=0,ddof=1)/np.sqrt(n)).tolist())

    union = np.zeros((len(weights),n,2),bool)
    joint = np.zeros((n,2))
    results = {}
    for path in paths["series"]:
        name,key,design = path["name"],path["experiment"],path["design"]
        if not name or name in results:
            raise ValueError("give unique path names")
        limit,_,reference,schedule = signatures[key]
        absolute = path.get("absolute_target_rad")
        if absolute is not None:
            if np.shape(absolute)!=(2,) or not np.isfinite(absolute).all():
                raise ValueError("supply a finite absolute target pair")
            reference = None
        windows = np.asarray(schedule[design],float)
        m = len(windows)
        dwell = path["dwell_s"]
        if (not m or windows.shape!=(m,2) or not np.isfinite(windows).all()
                or np.any(windows[:,0]>=windows[:,1]) or np.any(windows[1:,0]<windows[:-1,1])
                or not 0<=dwell<np.inf or not 0<=limit<np.inf):
            raise ValueError("check ordered nonoverlapping windows, dwell and limit")
        B = np.zeros((len(factors),m,2))
        for k,v in path["factors_rad"].items():
            if not k.strip() or np.shape(v)!=(m,2) or not np.isfinite(v).all():
                raise ValueError("supply two finite coefficients per exposure")
            B[factors.index(k)] = v
        for r in rows:
            if absolute is None and (r["experiment"],r["design"])==(key,design) and any(
                    not np.array_equal(B[i,r["window"]],r.get("factors_rad",{}).get(k,[0,0]))
                    for i,k in enumerate(factors)):
                raise ValueError("match path and prediction factors")
        if reference is not None and np.any(B[:,reference]):
            raise ValueError("use delta factors zero at the reference")
        risk = np.zeros((n,2))
        cdf = np.zeros((n,m,2))
        marginal = np.zeros_like(cdf)
        for i,(row,w,shift) in enumerate(zip(selected[key],weights,shifts)):
            gates = row["designs"][design]["exposures"]
            field = "delta_rad" if absolute is None else "reading_rad"
            if absolute is not None and any(field not in g for g in gates):
                raise ValueError("absolute paths require archived reading_rad")
            known = np.array([g.get(field) is not None for g in gates])
            vals = np.asarray([g[field] if ok else [0.,0.] for g,ok in zip(gates,known)],float)
            if absolute is not None:
                vals = vals-absolute
            if vals.shape!=(m,2) or not np.isfinite(vals).all():
                raise ValueError("check archived drift vectors")
            delta = vals+np.einsum("nf,ftc->ntc",z+shift,B)
            failed = (np.linalg.norm(delta,axis=2)>limit)&known
            bounds = np.stack((failed,failed|~known),axis=2)
            marginal += w*bounds
            any_bad = bounds.any(axis=1)
            risk += w*any_bad
            union[i] |= any_bad
            # A passing contiguous suffix beginning at or before each deadline.
            suffix = np.ones((n,2),bool)
            settled = np.zeros_like(bounds)
            for j in reversed(range(m)):
                if j+1<m and windows[j,1]!=windows[j+1,0]:
                    break
                suffix &= ~bounds[:,j,::-1]
                if windows[-1,1]-windows[j,0]>=dwell:
                    settled[:,j] = suffix
            cdf += w*np.logical_or.accumulate(settled,axis=1)
        results[name] = dict(windows_s=windows.tolist(),limit_rad=limit,dwell_s=dwell,
                             risk=estimate(risk),window_risk=estimate(marginal),
                             settled_by_open_s=estimate(cdf))
        if absolute is not None:
            results[name]["absolute_target_rad"] = list(absolute)
        if "continuous" in path:
            request = path["continuous"]
            if "archive_factors_rad" in request:
                if "scenarios" in request or set(request["archive_factors_rad"])!=set(ids):
                    raise ValueError("match archive factors to scenario ids instead of supplying scenarios")
                cases = {}
                for sid,draw in zip(ids,selected[key]):
                    trace = draw["designs"][design].get("trajectory",{})
                    if absolute is not None:
                        trace = dict(trace,origin_rad=absolute,missing_reference=False)
                        if "jsonl" not in trace:
                            trace["delta_rad"] = [None if r is None else np.subtract(r,absolute).tolist()
                                                  for r in trace["reading_rad"]]
                    elif trace.get("missing_reference") and "jsonl" not in trace:
                        times = trace["times_s"]
                        trace = dict(trace,delta_rad=[None]*len(times),bounded=True,complete=False,
                                     known=[a==b for a,b in zip(times,times[1:])])
                    if "jsonl" in trace:
                        if "origin_rad" not in trace and not trace.get("missing_reference"):
                            raise ValueError("streamed journals require a valid reference")
                        coeff = request["archive_factors_rad"][sid]
                        cases[sid] = dict(trace,factors_rad=list(coeff),archive_coefficients=coeff)
                        continue
                    if not (trace.get("complete") or (trace.get("bounded") and "known" in trace)) or "delta_rad" not in trace:
                        raise ValueError("require complete archived instantaneous deltas")
                    cases[sid] = dict(trace,factors_rad=request["archive_factors_rad"][sid])
                request = dict(request,scenarios=cases)
            results[name]["continuous"] = _continuous(request,factors,ids,
                weights,z,shifts,limit,dwell)
    if not results:
        raise ValueError("select at least one path")
    for w,events in zip(weights,union):
        joint += w*events
    return dict(count=n,seed=seed,series=results,any_failure=estimate(joint))


def predict(*, experiments, scenarios, observations, targets, noise_rad2, source, paths=None, replay=None, stream_trajectories=False):
    """Each named factor is one independent standard-normal latent variable."""
    if stream_trajectories:
        from tempfile import TemporaryDirectory
        if not replay:
            raise ValueError("stream trajectories during replay")
        with TemporaryDirectory() as root:
            jobs = {k:dict(study=dict(v["study"],_spool=Path(root))) if "study" in v else v
                    for k,v in experiments.items()}
            return predict(experiments=jobs,scenarios=scenarios,observations=observations,
                           targets=targets,noise_rad2=noise_rad2,source=source,paths=paths,replay=replay)
    if replay is not None:
        from copy import deepcopy
        from .archive_monitor import refinement
        reports = {k:refinement(**v["study"]) if "study" in v else v
                   for k,v in experiments.items()}
        kwargs = dict(experiments=reports,observations=observations,targets=targets,
                      noise_rad2=noise_rad2,source=source)
        result = predict(**kwargs,scenarios=scenarios,paths=paths)
        if "crossed" in replay:
            if set(replay)!={"mesh","time","crossed"}:
                raise ValueError("provide mesh, time and crossed replay together")
            names = set(replay["crossed"]["levels"])
            if any(set(spec["levels"])!=names for spec in replay.values()):
                raise ValueError("cross the same experiments")
            for name in names:
                levels = {spec["levels"][name] for spec in replay.values()}
                if len(levels)!=3 or any(row["choices"][name][0] in levels for row in scenarios):
                    raise ValueError("use distinct crossed levels")
        elif not replay or set(replay)-{"mesh","time"}:
            raise ValueError("select mesh or time replay")
        result["replay"] = {}
        for label,spec in replay.items():
            changes = spec["levels"]
            if not changes or changes.keys()-reports.keys():
                raise ValueError("identify changed experiments")
            paired = deepcopy(scenarios)
            for row in paired:
                for name,level in changes.items():
                    old,index = row["choices"][name]
                    a,b = (reports[name]["results"][k] for k in (old,level))
                    def signature(r):
                        return (r["limit_rad"],r["target_rad"],r["reference_index"],
                            [(d.get("physical_id"),d["probability"],{n:(v.get("identity_inputs"),[g["window_s"] for g in v["exposures"]])
                              for n,v in d["designs"].items()}) for d in r["draws"]])
                    if signature(a)!=signature(b):
                        raise ValueError("retain paired windows and draw weights on replay with matching physical inputs")
                    row["choices"][name] = [level,index]
            updated = predict(**kwargs,scenarios=paired,paths=spec.get("paths",paths))
            updated["target_change_rad"] = np.subtract(updated["target_mean_rad"],
                                                       result["target_mean_rad"]).tolist()
            updated["levels"] = changes
            result["replay"][label] = updated
        if "crossed" in replay:
            mesh,time,both = (result["replay"][k] for k in ("mesh","time","crossed"))
            def contrasts(base,m,t,b):
                dm = np.subtract(m,base)
                dt = np.subtract(t,base)
                return dict(mesh_at_base=dm.tolist(),time_at_base=dt.tolist(),
                            mesh_at_fine_time=np.subtract(b,t).tolist(),
                            time_at_fine_mesh=np.subtract(b,m).tolist(),
                            interaction=(np.subtract(b,m)-dt).tolist())
            corners = [result,mesh,time,both]
            result["contrasts"] = dict(
                mean_rad=contrasts(*(r["target_mean_rad"] for r in corners)),
                covariance_rad2=contrasts(*(r["target_covariance_rad2"] for r in corners)),
                probabilities={key:contrasts(*(r["probabilities"][key] for r in corners))
                               for key in result["probabilities"]})
        return result
    if not isinstance(source,str) or not source.strip() or not observations or not targets or not experiments:
        raise ValueError("identify experiments, observations, targets and source")
    prior = np.array([r["probability"] for r in scenarios],float)
    if prior.ndim!=1 or not np.all(prior>0) or not abs(prior.sum()-1)<=1e-12:
        raise ValueError("give a normalized positive joint scenario prior")
    ids = [r["id"] for r in scenarios]
    if len(set(ids))!=len(ids):
        raise ValueError("duplicate scenario id")
    rows = observations+targets
    factors = sorted({k for r in rows for k in r.get("factors_rad",{})})
    if paths is not None:
        factors = sorted(set(factors).union(*(p["factors_rad"] for p in paths["series"])))
        extra = {k for p in paths["series"] for label,group in p.get("continuous",{}).items()
                 for trajectory in group.values()
                 for k in (trajectory if label=="archive_factors_rad" else trajectory["factors_rad"])}
        factors = sorted(set(factors)|extra)
    B = np.zeros((2*len(rows),len(factors)))
    for j,r in enumerate(rows):
        if r["experiment"] not in experiments or type(r["window"])!=int or r["window"]<0:
            raise ValueError("select an experiment and nonnegative window index")
        for k,v in r.get("factors_rad",{}).items():
            if np.shape(v)!=(2,) or not k.strip():
                raise ValueError("name each two-axis discrepancy factor")
            B[2*j:2*j+2,factors.index(k)] = v
    y = np.asarray([r["delta_rad"] for r in observations],float)
    N = np.asarray(noise_rad2,float)
    d = y.size
    if (y.shape!=(len(observations),2) or N.shape!=(d,d)
            or not all(np.isfinite(x).all() for x in (y,N,B))
            or not np.allclose(N,N.T,atol=0,rtol=1e-12)):
        raise ValueError("check observation and noise arrays")
    try:
        np.linalg.cholesky(N)
    except np.linalg.LinAlgError as e:
        raise ValueError("give positive definite noise") from e
    A,T = B[:d],B[d:]
    L = np.linalg.cholesky(N+A@A.T)
    gain = np.linalg.solve(L.T,np.linalg.solve(L,A)).T
    # Joseph form keeps the within-scenario covariance positive semidefinite.
    residual = T@(np.eye(len(factors))-gain@A)
    G = T@gain
    within = residual@residual.T+G@N@G.T
    scores,means,selected = [],[],{k:[] for k in experiments}
    shifts = []
    signatures = {}
    windows = None
    for s,p in zip(scenarios,prior):
        if set(s["choices"])!=set(experiments):
            raise ValueError("pair every experiment in each scenario")
        for key,study in experiments.items():
            level,index = s["choices"][key]
            draws = study["results"][level]["draws"]
            if type(index)!=int or not 0<=index<len(draws):
                raise ValueError("invalid archive draw")
            result = study["results"][level]
            signature = (result["limit_rad"],result["target_rad"],result["reference_index"],
                         {name:[g["window_s"] for g in design["exposures"]]
                          for name,design in draws[index]["designs"].items()})
            if signatures.setdefault(key,signature)!=signature:
                raise ValueError("match archive design decisions within each experiment")
            selected[key].append(draws[index])
        gates = [selected[r["experiment"]][-1]["designs"][r["design"]]["exposures"][r["window"]]
                 for r in rows]
        times = [g["window_s"] for g in gates]
        if windows is not None and times!=windows:
            raise ValueError("match windows across scenarios")
        windows = times
        values = np.asarray([g.get("delta_rad") for g in gates],float)
        if values.shape!=(len(rows),2) or not np.isfinite(values).all():
            raise ValueError("need complete predictions for selected gates")
        error = y.ravel()-values.ravel()[:d]
        shifts.append(gain@error)
        z = np.linalg.solve(L,error)
        scores.append(np.log(p)-.5*(z@z))
        means.append(values.ravel()[d:]+G@error)
    if not np.isfinite(scores).all() or not np.isfinite(means).all():
        raise ValueError("check prediction and residual scales")
    weights = softmax(scores)
    mean = weights@means
    centered = means-mean
    covariance = within+centered.T@(weights[:,None]*centered)
    result = dict(source=source,probabilities=dict(zip(ids,weights.tolist())),
                target_mean_rad=mean.reshape(-1,2).tolist(),target_covariance_rad2=covariance.tolist(),
                component_means_rad=np.asarray(means).reshape(len(ids),-1,2).tolist(),
                within_rad2=within.tolist(),
                archive_only={k:_summary(draws,weights,list(draws[0]["designs"]))
                              for k,draws in selected.items()})
    if paths is not None:
        result["paths"] = _paths(paths,ids,factors,selected,signatures,weights,shifts,gain,A,N,rows)
    return result


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    print(json.dumps(predict(**project.loads(parser.parse_args().job.read_text())),allow_nan=False))

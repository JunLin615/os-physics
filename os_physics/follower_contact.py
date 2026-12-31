"""One-sided follower quadrature on moving, outward-oriented P1 triangle skins."""
import numpy as np

from .overlap import TRIANGLE_RULE


def _skin(rows, nodes_m, temperature_K):
    x = np.asarray(nodes_m,float)
    t = np.asarray(temperature_K,float)
    if (x.ndim != 2 or x.shape[1] != 3 or not np.isfinite(x).all()
            or t.shape != (len(x),) or not np.isfinite(t).all() or min(t,default=0.) <= 0):
        raise ValueError("give finite current xyz and a positive temperature per node")
    if (rows.ndim != 2 or rows.shape[1] != 3 or rows.dtype.kind not in "iu"
            or not rows.size or rows.min() < 0 or rows.max() >= len(x)
            or len(np.unique(np.sort(rows,axis=1),axis=0)) != len(rows)):
        raise ValueError("give distinct local triangle triples per body")
    tri = x[rows]
    edge = tri[:,1:]-tri[:,:1]
    cross = np.cross(edge[:,0],edge[:,1])
    size = np.linalg.norm(cross,axis=1)
    if np.any(size <= 0) or not np.isfinite(size).all() or np.any(np.linalg.cond(edge)>1e8):
        raise ValueError("degenerate or ill-conditioned current triangle")
    return dict(x=x,t=t,rows=rows,tri=tri,n=cross/size[:,None],area=size/2,
                dual=np.linalg.pinv(edge),lo=tri.min(axis=1),hi=tri.max(axis=1),
                forces=np.zeros_like(x),power=np.zeros_like(t))


def _nearest(point, normal, skins, options):
    hits = []
    for target,law in options.items():
        surface = skins[target]
        reach = law["search_m"]
        candidates = ((surface["lo"] <= point+reach).all(axis=1)
                      & (surface["hi"] >= point-reach).all(axis=1)
                      & (surface["n"] @ normal < 0))
        for j in np.flatnonzero(candidates):
            delta = point-surface["tri"][j,0]
            gap = float(delta @ surface["n"][j])
            if abs(gap) > reach:
                continue
            uv = delta @ surface["dual"][j]
            shape = np.r_[1-uv.sum(),uv]
            if min(shape) < -1e-12:
                continue
            shape = np.maximum(0.,shape)
            metric = gap if law.get("competition") == "minimum_gap" else abs(gap)
            hits.append((metric,target,int(j),gap,shape/shape.sum()))
    if hits:
        hits.sort(key=lambda h:h[:3])
        return hits[0], len(hits)


def _scatter(skin, face, shape, force, heat):
    ids = skin["rows"][face]
    skin["forces"][ids] += shape[:,None]*force
    skin["power"][ids] += shape*heat


def _lanes(options):
    """Explicit parallel subareas have fixed target identity, including when open."""
    if any("area_fraction" in law for law in options.values()):
        if (not all(0 < law.get("area_fraction",0.) <= 1 for law in options.values())
                or abs(sum(law["area_fraction"] for law in options.values())-1.) > 1e-12):
            raise ValueError("positive area_fraction must sum to one per source")
        return [(options[k]["area_fraction"],{k:options[k]}) for k in sorted(options)]
    return [(1.,options)]


def _step(skins, search, previous, *, friction=None, split=False, replay=None, opening_areas=None, conducting=(), seed_panels=None, projection=None, slip_sides=None):
    if type(split) is not bool or split and any(
            law.get("competition")!="minimum_gap"
            for options in search.values() for law in options.values()):
        raise ValueError("split requires minimum_gap pairs")
    samples, active = [], {}
    panels = {}
    if slip_sides:
        from ._contact_slip import cutter
        divide,areas = cutter(slip_sides,friction[0],skins)
    prior = replay if replay is not None else (friction[0].get("panels") if friction else seed_panels)
    for source, options in search.items():
        left = skins[source]
        for lane,(fraction,subset) in enumerate(_lanes(options)):
            for i, tri in enumerate(left["tri"]):
                if split:
                    from ._contact_envelope import quadrature
                    old = prior[source][i] if prior is not None else None
                    from functools import partial
                    cut = partial(divide,source,i,subset) if slip_sides else None
                    rule = quadrature(tri,left["n"][i],skins,subset,old,replay is not None,cut)
                    panels.setdefault(source,[]).append([])
                else:
                    rule = ((w,1/3) for w in TRIANGLE_RULE)
                for q,(w,weight,*detail) in enumerate(rule):
                    area = float(left["area"][i]*fraction*weight if split
                                 else left["area"][i]*fraction/3)
                    q += 3*lane
                    point = w @ tri
                    key = source,i,q
                    if projection is None:
                        hit = _nearest(point,left["n"][i],skins,subset)
                    else:
                        from ._partition_projection import project
                        window = projection[0][key]
                        hit,entry = project(key,skins,projection[1],window)
                    partner = hit[0][1] if hit else None
                    active[key] = partner
                    sample = dict(source=source,face=i,quadrature=q,area_m2=area,
                                  point_m=point.tolist(),target=partner,candidates=0,
                                  changed_body=key in previous and previous[key] != partner)
                    if split:
                        piece,parent,local,ratio = detail
                        if q%6==0:
                            panels[source][i].append(piece.tolist())
                        sample.update(source_shape=w.tolist(),changed_body=None,
                                      fraction=float(weight))
                        if friction or seed_panels is not None:
                            sample["_parent"] = parent,local,ratio
                    if "area_fraction" in next(iter(subset.values())):
                        sample.update(area_fraction=fraction, assigned_target=next(iter(subset)),
                                      local_quadrature=q%3)
                    if projection is not None:
                        sample.update(window=window,entry_shape=entry)
                    samples.append(sample)
                    if not hit:
                        continue
                    (_,target,j,gap,v),count = hit
                    right = skins[target]
                    law = options[target]
                    if projection is not None:
                        sample["lever_gap_m"] = float((point-right["tri"][j,0]) @ right["n"][j])
                    pressure = law["kn_Pa_m"]*max(-gap,0.)
                    force = pressure*area*right["n"][j]
                    difference = v @ right["t"][right["rows"][j]] - w @ left["t"][left["rows"][i]]
                    hold = None
                    if conducting:
                        hold = conducting.get((*key,target,j),conducting.get(key,conducting.get((source,i))))
                    if hold:
                        sample["conduct_until_open" if hold>0 else "insulate_until_closed"] = True
                    active_heat = gap<=0 if hold is None else hold>0
                    heat = float(difference*area*(law["h_W_m2K"]+law.get("slope_W_KN",0.)*pressure)
                                 if active_heat else 0.)
                    _scatter(left,i,w,force,heat)
                    _scatter(right,j,v,-force,-heat)
                    sample.update(candidates=count,target_face=j,target_shape=v.tolist(),gap_m=gap,
                                  pressure_Pa=pressure,force_N=force.tolist(),heat_W=heat)
    extra = {}
    if slip_sides:
        extra["carried_cone"] = dict(sides=slip_sides,**areas)
    if friction is not None:
        from .follower_friction import apply
        state, dt, trial = friction
        if split:
            from ._contact_envelope import remap
            state = remap(state,samples)
            trial["panels"] = panels
        if opening_areas is not None:
            from ._partition_joint import opening
            state,ledger = opening(skins,search,samples,state,opening_areas,dt)
            extra.update(openings=ledger,released_J=sum(r["released_J"] for r in ledger))
        memory, work = apply(skins, search, samples, state, dt)
        trial.update(memory)
        extra.update(slip_work_J=work, cumulative_slip_J=memory["cumulative_slip_J"])
        if "wear" in memory:
            located = sum(v[0] for k,v in memory["wear"])
            extra.update(located_slip_J=located,unlocated_slip_J=memory["cumulative_slip_J"]-located)
    if projection is not None and friction is not None:
        extra["normal_impulse_Ns"] = sum(s.get("pressure_Pa",0.)*s["area_m2"]*dt for s in samples)
    if split and friction is None:
        extra["panels"] = panels
    bodies = {}
    for name,skin in skins.items():
        f,p = skin["forces"],skin["power"]
        if not np.isfinite(f).all() or not np.isfinite(p).all():
            raise ValueError("nonfinite contact reaction")
        bodies[name] = dict(loads_N=f.tolist(),nodal_power_W=p.tolist(),
                            force_N=f.sum(axis=0).tolist(),heat_W=float(p.sum()),
                            moment_Nm=np.cross(skin["x"],f).sum(axis=0).tolist())
        if friction is not None:
            bodies[name]["friction_J"] = skin["friction_J"]
    residual = {k:np.sum([r[k] for r in bodies.values()],axis=0).tolist()
                for k in ("force_N","moment_Nm","heat_W")}
    if friction is not None:
        residual["heat_W"] -= (work+extra.get("released_J",0.))/dt
    return dict(bodies=bodies,samples=samples,residual=residual,**extra,
                unmapped_m2=sum(s["area_m2"] for s in samples if s["target"] is None),
                closed_m2=sum(s["area_m2"] for s in samples if s.get("gap_m",np.inf)<=0)),active


def solve(*, frame, bodies, pairs, steps, split=False):
    """Recompute closest admissible orthogonal projections at each supplied configuration."""
    if (not isinstance(frame,str) or not frame.strip() or not bodies or not pairs or not steps
            or any(not isinstance(k,str) or not k.strip() for k in bodies)):
        raise ValueError("give a frame, named triangle arrays, directed pairs and configurations")
    search = _search(bodies, pairs)
    history, previous = [], {}
    counts = None
    for state in steps:
        if set(state) != set(bodies):
            raise ValueError("give all current bodies at every step")
        skins = {name:_skin(np.asarray(rows),**state[name]) for name,rows in bodies.items()}
        lengths = [len(s["x"]) for s in skins.values()]
        if counts is not None and lengths != counts:
            raise ValueError("keep nodal identities across steps")
        counts = lengths
        result, previous = _step(skins,search,previous,split=split)
        history.append(result)
    return dict(frame=frame,history=history)


def _search(bodies, pairs, *, allow_friction=False):
    search, seen = {}, set()
    allowed = {"competition","area_fraction","source","target","kn_Pa_m","h_W_m2K","slope_W_KN","search_m"}
    if allow_friction:
        allowed.add("friction")
    for pair in pairs:
        source,target = pair["source"],pair["target"]
        key = frozenset((source,target))
        if len(key)!=2 or not key <= bodies.keys() or key in seen:
            raise ValueError("declare a distinct body pair in only one direction")
        seen.add(key)
        if allow_friction and "friction" in pair:
            from .follower_friction import check
            check(**pair["friction"])

        if (set(pair)-allowed
                or not 0 < pair["kn_Pa_m"] < np.inf or not 0 < pair["search_m"] < np.inf
                or not 0 <= pair["h_W_m2K"] < np.inf or not 0 <= pair.get("slope_W_KN",0.) < np.inf):
            raise ValueError("give positive search distance and stiffness, nonnegative conduction")
        search.setdefault(source,{})[target] = pair
    for options in search.values():
        if any("competition" in law for law in options.values()):
            if any(law.get("competition")!="minimum_gap" or "area_fraction" in law
                   for law in options.values()):
                raise ValueError("set minimum_gap on all competing pairs without area fractions")
        _lanes(options)
    return search

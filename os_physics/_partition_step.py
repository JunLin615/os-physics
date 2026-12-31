"""One-way thermal and quasistatic updates between conforming partition edits."""
from itertools import combinations

import numpy as np
from scipy.sparse import diags

from . import _sparse, solid
from .overlap import _array
from .partition_edit import _split, _flatten
from ._remap import _cells


def advance(mesh,fields,capacity,datum,duration,*,conductivity_W_mK,interfaces,
            material,fixed,source,substeps=1,cell_power_W=None,loads_N=None,follower=None,skin_history=None,_sweep=None,baths=None):
    """Independent thermal traces and a common displacement at bonded nodes."""
    if (type(substeps)!=int or substeps<1 or not isinstance(source,str) or not source.strip()
            or not 0<duration<np.inf):
        raise ValueError("give a source and positive interval and substeps")
    groups = _split(mesh,capacity)
    initial = _flatten(fields,groups)
    cells,x,V = _cells(mesh)
    labels = list(zip(mesh["cell_bodies"],mesh["cell_regions"]))
    widths = [len(g["nodes"]) for g in groups.values()]
    n = sum(widths)
    trace = np.empty_like(cells)
    temperature = np.empty(n)
    slices = {}
    offset = 0
    for key,part in groups.items():
        m = len(part["nodes"])
        sl = slices[key] = slice(offset,offset+m)
        if initial[key]["nodes"]!=part["nodes"]:
            raise ValueError("match material node IDs")
        temperature[sl] = _array(initial[key]["temperature_K"],(m,),"temperature_K")
        trace[part["cells"]] = offset+np.asarray(part["tetrahedra"])
        offset += m
    k = np.array([conductivity_W_mK[name] for _,name in labels],float)
    cap = np.array([capacity[name] for _,name in labels],float)
    if (k.shape!=V.shape or cap.shape!=V.shape or not np.isfinite([k,cap]).all()
            or min(k)<=0 or min(cap)<=0 or min(temperature)<=0):
        raise ValueError("use positive conductivities, capacities and temperatures")
    tail = np.linalg.inv(x[:,1:]-x[:,:1]).transpose(0,2,1)
    grad = np.concatenate((-tail.sum(axis=1,keepdims=True),tail),axis=1)
    L = _sparse.matrix(trace,(V*k)[:,None,None]*(grad @ grad.transpose(0,2,1)),n)
    power = np.zeros_like(V) if cell_power_W is None else _array(cell_power_W,V.shape,"cell powers")
    C,F = [np.bincount(trace.ravel(),np.repeat(v/4,4),minlength=n) for v in (cap*V,power)]
    faces, ids, blocks, lookup = interface_blocks(mesh, groups, cells, trace, labels, interfaces)
    if faces:
        L += _sparse.matrix(ids,blocks,n)
    if baths:
        if follower is not None:
            raise ValueError("bath traces require bonded intervals")
        G, ambient = bath_terms(mesh, baths, lookup, n)
        L += diags(G)
        external = G*ambient
        rejected = np.zeros(n)
    dt = duration/substeps
    contact_energy = np.zeros(n)
    dissipation = np.zeros(n)
    extra = {}
    dynamic = any("memory" in row for row in initial.values())
    if dynamic and follower is None:
        raise ValueError("material memory requires a dynamic follower interval")
    if follower is None:
        step = _sparse.factor(diags(C)+dt*L,"check thermal conditioning")
    else:
        from .partition_contact import _run
        args = (mesh,trace,lookup,C,L,F,temperature,datum,material,fixed,loads_N,
                cell_power_W,dt,substeps,groups,initial,duration)
        options = dict(follower,skin_history=skin_history,_sweep=_sweep)
        projection = options.pop("projection_windows",False)
        if type(projection) is not bool:
            raise ValueError("projection_windows must be boolean")
        if "projection_step_s" in options and not projection:
            raise ValueError("projection_step_s requires projection_windows")
        elastic = options.get("elastic_substeps")
        if "elastic_substeps" in options and (
                type(elastic) is not int or elastic<2 or "projection_step_s" not in options):
            raise ValueError("elastic_substeps needs at least two steps and projection_step_s")
        if "projection_order" in options and not projection:
            raise ValueError("projection_order requires projection_windows")
        if projection:
            from ._partition_projection import audit
            extra["projection_windows"] = audit(args,options,duration,substeps)
            options.pop("projection_order",None)
            options.pop("elastic_substeps",None)
        if "projection_step_s" in options:
            from ._partition_projection import schedule
            windows = schedule(extra["projection_windows"],options,duration,substeps,
                               options.pop("projection_step_s"))
            if elastic:
                # Use the undeformed windows only as predictors. Search
                # deformed surfaces anew during every equilibrium iteration.
                ticks = [0.,*windows]
                cuts = {}
                for a,b in zip(ticks,ticks[1:]):
                    last = a
                    for j in range(1,elastic):
                        t = a+(b-a)*(j/elastic)
                        if not last<t<b:
                            raise ValueError("elastic_substeps below time resolution")
                        cuts[t] = ()
                        last = t
                    cuts[b] = ()
                extra["projection_windows"]["predictor_only"] = True
                run = _run(*args,**options,_cuts=cuts)
            else:
                run = _run(*args,**options,_cuts=dict.fromkeys(windows,()),_windows=windows)
        elif "opening_time_s" in options:
            from ._partition_clock import resolve
            run = resolve(_run,args,options,duration,substeps)
        else:
            run = _run(*args,**options)
        extra["contact_steps"] = []
    scheduled = follower and (follower.get("load_changes") or "opening_time_s" in follower
                              or "projection_step_s" in follower)
    supplied = duration*F
    total = float(duration*power.sum())
    if scheduled:
        supplied = np.zeros_like(F)
        total = 0.
    old = temperature.copy()
    exchange = np.zeros(n)
    for item in (range(substeps) if follower is None else run):
        if follower is None:
            temperature = step(C*temperature+dt*(F+external if baths else F))
            if baths:
                rejected += dt*G*(temperature-ambient)
        else:
            temperature,energy,mechanics,record,active = item
            if scheduled:
                dt = record["dt_s"]
                supplied += dt*active
                total += record["input_J"]
            contact_energy += energy
            if "constitutive" in record:
                heat = np.asarray([r["dissipated_J"] for r in record["constitutive"]])
                np.add.at(dissipation,trace,heat[:,None]/4)
            if "skin_history" in record:
                extra["skin_history"] = record.pop("skin_history")
            if elastic:
                contact = record["contact"]
                contact["normal_impulse_Ns"] = dt*sum(
                    s.get("pressure_Pa",0.)*s["area_m2"] for s in contact["samples"])
            extra["contact_steps"].append(record)
        if not np.isfinite(temperature).all() or min(temperature)<=0:
            raise ValueError("invalid updated temperature")
        for face,local,block in zip(faces,ids,blocks):
            energy = dt*(block @ temperature[local])
            exchange[local] += energy
            face["left_to_right_J"] += float(energy[:3].sum())
    if scheduled:
        substeps = len(extra["contact_steps"])
        if dynamic:
            from math import fsum
            work = [s["structure"]["work"] for s in extra["contact_steps"]]
            totals = {k:fsum(w[k] for w in work) for k in work[0] if k.endswith("_J")}
            if "supports" in work[0]:
                totals["support_J"] = {name:fsum(w["supports"][name]["constraint_J"] for w in work)
                                       for name in work[0]["supports"]}
            extra["work"] = totals
    if follower is None:
        names = sorted(set(mesh["cell_regions"]))
        mechanics = solid.solve(nodes_m=mesh["nodes_m"],tetrahedra=mesh["tetrahedra"],
            frame=mesh["frame"],fixed=fixed,loads_N=loads_N,materials=[material[m] for m in names],
            material_ids=[names.index(m) for _,m in labels],
            cell_mean_K=(temperature[trace].mean(axis=1)-datum).tolist())
    u = np.asarray(mechanics["displacement_m"])
    result,budgets = {},{}
    stored = C*(temperature-old)
    for (body,name),sl in slices.items():
        nodes = groups[body,name]["nodes"]
        result.setdefault(body,{})[name] = dict(nodes=nodes,temperature_K=temperature[sl].tolist(),
                                                displacement_m=u[nodes].tolist())
        if dynamic:
            result[body][name]["memory"] = dict(initial[body,name]["memory"],
                velocity_m_s=np.asarray(mechanics["velocity_m_s"])[nodes].tolist())
            if name in (follower.get("relaxation_laws") or {}):
                from ._partition_relax import KEYS
                internal = initial[body,name]["memory"]["internal"].copy()
                rows = [record["constitutive"][i] for i in groups[body,name]["cells"]]
                for j,key in enumerate(KEYS):
                    internal[key] = [r["viscous_strain"][j] for r in rows]
                result[body][name]["memory"]["internal"] = internal
        change,load,out = (float(a[sl].sum()) for a in (stored,supplied,exchange))
        budgets.setdefault(body,{})[name] = dict(stored_J=change,input_J=load,net_out_J=out,
                                                  imbalance_J=change-load+out)
        if baths:
            loss = float(rejected[sl].sum())
            budgets[body][name]["bath_out_J"] = loss
            budgets[body][name]["imbalance_J"] += loss
        if follower is not None:
            value = float(contact_energy[sl].sum())
            budgets[body][name]["contact_J"] = value
            budgets[body][name]["imbalance_J"] -= value
            if "constitutive" in record:
                loss = float(dissipation[sl].sum())
                budgets[body][name]["dissipated_J"] = loss
                budgets[body][name]["imbalance_J"] -= loss
    if follower is not None:
        extra["contact_J"] = float(contact_energy.sum())
        if follower.get("release_heat"):
            extra["released_J"] = sum(s["contact"]["released_J"] for s in extra["contact_steps"])
        if "constitutive" in record:
            extra["dissipated_J"] = float(dissipation.sum())
    if baths:
        extra["bath_out_J"] = float(rejected.sum())
    return dict(fields=result,materials=budgets,interfaces=faces,structure=mechanics,
                duration_s=duration,substeps=substeps,source=source,input_J=total,
                imbalance_J=float(stored.sum()-total+extra.get("bath_out_J",0.)-contact_energy.sum()-dissipation.sum()),**extra)


def bath_terms(mesh, baths, lookup, n):
    """Lump each Robin triangle onto the thermal trace of its sole owner."""
    owners = {}
    for i, cell in enumerate(mesh["tetrahedra"]):
        for face in combinations(sorted(cell), 3):
            owners[face] = None if face in owners else i
    xyz = np.asarray(mesh["nodes_m"], float)
    G, rhs = np.zeros(n), np.zeros(n)
    seen = set()
    for name, law in baths.items():
        if (set(law) != {"K", "W_m2K"} or not 0 < law["K"] < np.inf
                or not 0 <= law["W_m2K"] < np.inf or name not in mesh["faces"]):
            raise ValueError("give a boundary name, positive K and nonnegative W_m2K")
        for tri in mesh["faces"][name]:
            face = tuple(sorted(tri))
            cell = owners.get(face)
            if cell is None or face in seen:
                raise ValueError("use each exterior bath triangle once")
            seen.add(face)
            a, b, c = xyz[list(face)]
            g = law["W_m2K"]*np.linalg.norm(np.cross(b-a, c-a))/6
            ids = [lookup[cell][j] for j in face] if lookup is not None else list(face)
            G[ids] += g
            rhs[ids] += g*law["K"]
    return G, np.divide(rhs, G, out=np.ones(n), where=G > 0)


def interface_blocks(mesh, groups, cells, trace, labels, interfaces):
    """Consistent paired P1 heat conductance on each shared triangle."""
    laws = {}
    for law in interfaces:
        pair = frozenset(tuple(side) for side in law["sides"])
        h = law["W_m2K"]
        if (set(law)!={"sides","W_m2K"} or len(law["sides"])!=2 or len(pair)!=2 or
                pair in laws or not pair<=groups.keys() or not 0<=h<np.inf):
            raise ValueError("give unique interface pairs and nonnegative conductance")
        laws[pair] = h
    owners,faces,blocks,ids = {},[],[],[]
    used = set()
    xyz = np.asarray(mesh["nodes_m"],float)
    lookup = [dict(zip(nodes,dofs)) for nodes,dofs in zip(cells,trace)]
    for j,cell in enumerate(cells):
        for face in combinations(sorted(cell),3):
            i = owners.setdefault(face,j)
            if labels[i]==labels[j]:
                continue
            pair = frozenset([labels[i],labels[j]])
            if pair not in laws:
                raise ValueError("declare every interface, including insulated pairs")
            used.add(pair)
            a,b,c = xyz[list(face)]
            area = np.linalg.norm(np.cross(b-a,c-a))/2
            left,right = ([lookup[q][node] for node in face] for q in (i,j))
            G = laws[pair]*area/12*(np.eye(3)+1.)
            blocks.append(np.block([[G,-G],[-G,G]]))
            ids.append(left+right)
            faces.append(dict(nodes=list(map(int,face)),cells=[i,j],area_m2=float(area),
                              sides=[list(labels[i]),list(labels[j])],left_to_right_J=0.))
    if used!=laws.keys():
        raise ValueError("declared interface no longer present")
    return faces, ids, blocks, lookup

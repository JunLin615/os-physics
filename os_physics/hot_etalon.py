"""Implicit standing-wave heating in a plane stack on a thermal network."""
import math

import numpy as np

from . import etalon, film, thermal


def _finite(x, label):
    if type(x) not in (float,int) or not math.isfinite(x):
        raise ValueError(f"expected finite {label}")
    return x


def solve(*, optics, network, coupling, reference_K, steps, tolerance_K,
          max_iterations, relaxation=1., laminate=None, spatial=None):
    """Recompute layer absorption at each trial temperature from the same incident packet."""
    return _solve(optics=optics,network=network,coupling=coupling,reference_K=reference_K,
                  steps=steps,tolerance_K=tolerance_K,max_iterations=max_iterations,
                  relaxation=relaxation,laminate=laminate,spatial=spatial)


def case_key(case):
    from .shutters import HeatSteps
    steps = case.get("steps")
    return dict(case,steps=steps.identity) if isinstance(steps,HeatSteps) else case


def advance(case, *, budget, checkpoint=None, rounds=False, accepted=None):
    """Budget outer iterations or innermost optical rounds. Return newly accepted steps."""
    import hashlib
    import json

    def digest(data):
        raw = json.dumps(data,sort_keys=True,separators=(",",":"),allow_nan=False)
        return hashlib.sha256(raw.encode()).hexdigest()

    if type(budget)!=int or budget<=0:
        raise ValueError("give a positive iteration budget")
    from ._wave_budget import Rounds
    spatial = case.get("spatial") or {}
    if type(rounds)!=bool or (rounds and not any(spatial.get(k) is not None for k in ("lateral","cavity"))):
        raise ValueError("round budgets need lateral layers or a cavity")
    identity = case_key(case)
    key = digest(["rounds",identity] if rounds else identity)
    state = None
    if checkpoint is not None:
        state = checkpoint["state"]
        if state["case_sha256"]!=key or digest(state)!=checkpoint["digest"]:
            raise ValueError("optical heating case or checkpoint changed")
    meter = Rounds(budget,dict((state or {}).get("optical",{}))) if rounds else None
    page = _solve(**case,budget=None if rounds else budget,state=state,meter=meter,accepted=accepted)
    if rounds:
        page.update(used=budget-meter.remaining,unit="round")
    next_state = page.pop("pending",None)
    page.update(complete=next_state is None,checkpoint=None)
    if next_state is not None:
        next_state["case_sha256"] = key
        page["checkpoint"] = dict(state=next_state,digest=digest(next_state))
    return page


def _solve(*, optics, network, coupling, reference_K, steps, tolerance_K,
           max_iterations, relaxation=1., laminate=None, spatial=None, budget=None, state=None, accepted=None, meter=None):
    if (not steps or not coupling or len(coupling)!=len(optics["layers"])
            or _finite(reference_K,"reference_K")<=0 or _finite(tolerance_K,"tolerance_K")<=0
            or type(max_iterations) is not int or max_iterations<1
            or not 0<_finite(relaxation,"relaxation")<=1):
        raise ValueError("check steps, coupling, temperatures and iteration controls")
    if set(network)-{"initial_K","capacity_J_K","links","convection","radiation","power_W"}:
        raise ValueError("use a transient network with constant background loading")
    T = np.array(network["initial_K"],float)
    if T.ndim!=1 or not np.isfinite(T).all() or np.any(T<=0):
        raise ValueError("give positive node temperatures")
    background = np.asarray(network.get("power_W",np.zeros_like(T)),float)
    if background.shape!=T.shape:
        raise ValueError("give one background power per node")
    backing = cavity = None
    ids = []
    strain_axes = {}
    if spatial is not None:
        if laminate is not None or set(spatial)-{"rear_m","backing","cavity","lateral"}:
            raise ValueError("use spatial rear_m without the uniform laminate")
        cavity = spatial.get("cavity")
        lateral = spatial.get("lateral")
        if lateral is not None:
            lateral = dict(lateral,reference_n=[a["n"] for a in optics["layers"]],
                           reference_m=[a["thickness_m"] for a in optics["layers"]])
        if "backing" in spatial:
            from ._etalon_backing import trace
            if "rear_m" in spatial:
                raise ValueError("choose backing or prescribed rear_m")
            backing,coverage = trace(optics,**spatial["backing"])
        shape = np.asarray(optics["packet"]["plane"]["ex"]).shape[:2]
        rear = np.asarray(spatial.get("rear_m",np.zeros(shape)),float)
        if rear.shape!=shape or not np.isfinite(rear).all():
            raise ValueError("give one rear displacement per pixel")
        nominal = sum(layer["thickness_m"] for layer in optics["layers"])
    for link in coupling:
        if spatial is not None:
            if "strain_plane" in link:
                if (link["strain_plane"] not in ("backing","film") or backing is None
                        or (link["strain_plane"]=="film" and not
                            (spatial["backing"].get("membrane") or {}).get("elastic"))):
                    raise ValueError("film strain plane needs elastic membrane")
            if "principal_per_strain" in link:
                law = link["principal_per_strain"]
                if (backing is None or lateral is None or not isinstance(law,dict)
                        or set(law)!={"source","coefficient"} or not isinstance(law["source"],str)
                        or not law["source"].strip() or (lateral.get("principal") is not None and
                        (len(lateral["principal"])!=len(coupling) or lateral["principal"][len(ids)] is not None))):
                    raise ValueError("strain axes require a backing, lateral propagation and one sourced law")
                strain_axes[len(ids)] = law["source"],_finite(law["coefficient"],"principal slope")
            if "dn_per_strain" in link:
                law = np.asarray(link["dn_per_strain"],float)
                if backing is None or law.shape!=(3,) or not np.isfinite(law).all():
                    raise ValueError("strain response needs backing and three finite slopes")
            if "plane_stress_nu" in link and (backing is None or not
                    -1<_finite(link["plane_stress_nu"],"Poisson ratio")<.5):
                raise ValueError("plane stress needs a backing and physical Poisson ratio")
            i = np.asarray(link["nodes"])
            if (i.shape!=shape or i.dtype.kind not in "iu" or np.any(i<0) or np.any(i>=len(T))
                    or set(link)-{"nodes","dn_per_K","dk_per_K","alpha_z_per_K","dn_per_strain","plane_stress_nu","principal_per_strain","strain_plane"}):
                raise ValueError("give valid pixel nodes and material slopes")
            ids.append(i)
            continue
        i = link["node"]
        if type(i) is not int or not 0<=i<len(T) or set(link)-{"node","dn_per_K","dk_per_K"}:
            raise ValueError("use valid thermal node indices and optical slopes")
        ids.append(i)
    if laminate is not None and (set(laminate)!={"layers","radius_m"}
            or len(laminate["layers"])!=len(ids) or any(
                set(a)-{"E_Pa","nu","alpha_per_K","intrinsic_Pa"} for a in laminate["layers"])):
        raise ValueError("give mechanical properties per optical layer and a radius")

    history = []
    time = 0.
    start = used = 0
    if state is not None:
        start,time = state["step"],state["time_s"]
        T = np.array(state["temperature_K"],float)

    def page(**extra):
        result = dict(source=optics["source"],steps=history,temperature_K=T.tolist(),
                      absorbed_J=math.fsum(row["absorbed_W"]*steps[start+j]["dt_s"]
                                           for j,row in enumerate(history)),**extra)
        if budget is not None or meter is not None:
            result.update(start=start,used=used)
        return result

    for index in range(start,len(steps)):
        step = steps[index]
        dt = _finite(step["dt_s"],"dt_s")
        scale = _finite(step.get("power_factor",1.),"power_factor")
        if set(step)-{"dt_s","power_factor"} or scale<0 or not time<time+dt<math.inf:
            raise ValueError("give increasing times and nonnegative power factors")
        guess = T.copy()
        first = 1
        if state is not None:
            first = state["iteration"]
            guess = np.array(state["trial_K"],float)
            state = None
        for iteration in range(first,max_iterations+1):
            if used==budget:
                return page(pending=dict(step=index,time_s=time,iteration=iteration,
                                         temperature_K=T.tolist(),trial_K=guess.tolist()))
            used += 1
            layers = []
            for layer,link,i in zip(optics["layers"],coupling,ids):
                delta = guess[i]-reference_K
                if spatial is None:
                    delta = float(delta)
                layers.append(dict(layer,
                    n=layer["n"]+_finite(link.get("dn_per_K",0),"dn_per_K")*delta,
                    k=layer.get("k",0.)+_finite(link.get("dk_per_K",0),"dk_per_K")*delta))
                if spatial is not None:
                    alpha = _finite(link.get("alpha_z_per_K",0),"alpha_z_per_K")
                    layers[-1]["thickness_m"] = layer["thickness_m"]*(1.+alpha*delta)
                    layers[-1] = {k:np.asarray(v).tolist() for k,v in layers[-1].items()}
            if spatial is None:
                wave = etalon.solve(**dict(optics,layers=layers))
            else:
                if backing is not None:
                    rear,elastic = backing(guess-reference_K)
                    def strain(link):
                        if link.get("strain_plane")=="film":
                            return np.asarray(elastic["membrane"]["centre_strain_xy"])
                        return np.asarray(elastic["strain_xy"])
                    for layer,link,i,cold in zip(layers,coupling,ids,optics["layers"]):
                        if "plane_stress_nu" in link:
                            nu = link["plane_stress_nu"]
                            free = (guess[i]-reference_K)*link.get("alpha_z_per_K",0.)
                            trace_xy = strain(link)[...,:2].sum(axis=-1)
                            ez = free-nu/(1-nu)*(trace_xy-2*free)
                            layer["thickness_m"] = (cold["thickness_m"]*(1+ez)).tolist()
                        if "dn_per_strain" in link:
                            dn = strain(link) @ link["dn_per_strain"]
                            layer["n"] = (np.asarray(layer["n"])+dn).tolist()
                propagation = lateral
                if strain_axes:
                    laws = list(lateral.get("principal") or [None]*len(layers))
                    for j,(source,slope) in strain_axes.items():
                        xx,yy,gamma = np.moveaxis(strain(coupling[j]),-1,0)
                        angle = .5*np.arctan2(gamma,xx-yy)
                        split = slope*np.hypot(xx-yy,gamma)
                        layers[j]["n"] = (np.asarray(layers[j]["n"])-split/2).tolist()
                        laws[j] = dict(source=source,axis_rad=angle.tolist(),delta_n=split.tolist())
                    propagation = dict(lateral,principal=laws)
                from ._wave_budget import Pause
                try:
                    wave = etalon._solve(**dict(optics,layers=layers),rear_m=rear,nominal_m=nominal,
                                         cavity=cavity,lateral=propagation,meter=meter)
                except Pause as pause:
                    return page(pending=dict(step=index,time_s=time,iteration=iteration,
                                             temperature_K=T.tolist(),trial_K=guess.tolist(),
                                             optical=pause.state))
            heat = [scale*layer["absorbed_W"] for layer in wave["layers"]]
            power = background.copy()
            if spatial is None:
                np.add.at(power,ids,heat)
            else:
                for nodes,response in zip(ids,wave["layers"]):
                    np.add.at(power,nodes,scale*np.asarray(response["pixel_W"]))
            result = thermal.solve(**dict(network,initial_K=T.tolist(),times_s=[0.,dt],
                                            power_W=power.tolist()))
            updated = np.array(result["temperature_K"])
            if np.any(updated<=0) or not np.isfinite(updated).all():
                raise ValueError("invalid thermal state")
            error = float(np.max(abs(updated-guess)))
            if error<=tolerance_K:
                break
            guess += relaxation*(updated-guess)
        else:
            raise ValueError(f"unresolved optical heating in step {index}, mismatch {error} K")
        T = updated
        time += dt
        powers = {k:scale*wave[k] for k in ("incident_W","reflected_W","transmitted_W",
                                             "absorbed_W","imbalance_W")}
        row = dict(time_s=time,temperature_K=T.tolist(),trial_K=guess.tolist(),
                   mismatch_K=error,iterations=iteration,layer_W=heat,layers=layers,
                   thermal=result,**powers)
        if strain_axes:
            row["principal"] = laws
        if "reflection" in wave:
            row.update(reflection=wave["reflection"],transmission=wave["transmission"])
        else:
            row.update(removed_W=scale*wave["removed_W"],layer_rounds=wave["rounds"],
                       layer_residual=wave["relative_residual"],
                       reflected_xy_V_m=wave["reflected_xy_V_m"],
                       transmitted_xy_V_m=wave["transmitted_xy_V_m"])
        if spatial is not None:
            if backing is not None:
                row.update(backing=elastic,coverage=coverage)
            if cavity is not None:
                row["cavity"] = {k:(scale*v if k.endswith("_W") else v)
                                 for k,v in wave["cavity"].items() if k!="reflected_xy_V_m"}
            row["front_m"] = (rear-(sum(np.asarray(a["thickness_m"]) for a in layers)-nominal)).tolist()
            row["rear_m"] = rear.tolist()
            row["optical_node_W"] = (power-background).tolist()
        if laminate is not None:
            data = [dict(m,thickness_m=a["thickness_m"],delta_K=float(T[i]-reference_K))
                    for a,m,i in zip(layers,laminate["layers"],ids)]
            row["film"] = film.solve(data,laminate["radius_m"])
        history.append(row)
        if accepted is not None:
            if accepted(index,row,wave) is False and index+1<len(steps):
                if budget is None and meter is None:
                    raise ValueError("early pause requires a budget")
                return page(pending=dict(step=index+1,time_s=time,iteration=1,
                                         temperature_K=T.tolist(),trial_K=T.tolist()))
    return page(final_unit_response=wave)

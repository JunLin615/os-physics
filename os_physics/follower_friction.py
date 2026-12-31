"""Coulomb return map at material samples on a deforming source skin."""
import numpy as np

from .overlap import TRIANGLE_RULE


def check(kt_Pa_m, mu, heat_to_source, reentry_rate_per_s=None, wear_m3_J=None):
    if wear_m3_J is not None and not 0 <= wear_m3_J < np.inf:
        raise ValueError("require finite nonnegative wear_m3_J")
    if (not 0 < kt_Pa_m < np.inf or not 0 <= mu < np.inf or not 0 <= heat_to_source <= 1
            or reentry_rate_per_s is not None and not 0 <= reentry_rate_per_s < np.inf):
        raise ValueError("require positive kt, nonnegative mu and rate, heat fraction in [0,1]")


def _axes(skin, j):
    # In-plane orientation comes from the same labelled edge even under finite spin.
    u = skin["tri"][j, 1] - skin["tri"][j, 0]
    u /= np.linalg.norm(u)
    return np.stack([u, np.cross(skin["n"][j], u)])


def _transport(skin, old, j):
    i = old["face"]
    vector = old["elastic_m"] @ _axes(skin, i)
    if i == j:
        return vector
    # Minimal rotation between current facet normals, equivariant under common spin.
    a, b = skin["n"][[i, j]]
    if 1 + a @ b < 1e-10:
        raise ValueError("ambiguous antipodal friction transport, refine motion")
    return vector - (vector @ b)/(1 + a @ b)*(a+b)


def _return(s, skin, law, old, end):
    j, v = s["target_face"], s["target_shape"]
    n = skin["n"][j]
    limit = law["mu"]*s["pressure_Pa"]/law["kt_Pa_m"]
    trial = np.zeros(3)
    mode = "new"
    if old is not None and old["target"] == s["target"]:
        if old["active"]:
            mode = "carried"
            # Current image of the previous projection, not its saved world location.
            chord = v @ skin["tri"][j] - old["shape"] @ skin["tri"][old["face"]]
            trial = _transport(skin, old, j) + chord - (chord @ n)*n
        elif law.get("reentry_rate_per_s") is not None:
            mode = "reentered"
            trial = _transport(skin, old, j)
            trial *= np.exp(-law["reentry_rate_per_s"]*(end-old["time_s"]))
            # Clipping a memory is not slip and does not heat either side.
            length = np.linalg.norm(trial)
            if length > limit:
                trial *= limit/length
    length = np.linalg.norm(trial)
    slip = max(0., length-limit)
    elastic = trial if length <= limit else trial*(limit/length)
    force = -law["kt_Pa_m"]*s["area_m2"]*elastic
    work = float(slip*law["mu"]*s["pressure_Pa"]*s["area_m2"])
    s.update(transport=mode, sliding=bool(length > limit), slip_m=float(slip),
             tangential_N=force.tolist(), slip_work_J=work)
    memory = dict(target=s["target"], face=j, shape=v, time_s=end, active=True,
                  elastic_m=(_axes(skin, j) @ elastic).tolist())
    return memory, force, work


def apply(skins, search, samples, state, dt):
    """Apply a trial step. Never advance history on a nonlinear correction."""
    end = state["time_s"] + dt
    previous = {tuple(key): value for key, value in state["anchors"]}
    # Independent of spring lifetime. Track extensive work and source volume
    # even on a site that later leaves the partner or changes to another.
    wear = {tuple(k): list(v) for k, v in state.get("wear", [])}
    if len(wear)!=len(state.get("wear",[])) or len(previous)!=len(state["anchors"]):
        raise ValueError("duplicate stored work or spring")
    tracking = "wear" in state or any(
        "area_fraction" in law or law.get("friction", {}).get("wear_m3_J") is not None
        for pairs in search.values() for law in pairs.values())
    heat_history = {tuple(k):list(v) for k,v in state.get("heat",[])}
    anchors = []
    work = 0.
    for skin in skins.values():
        skin["friction_J"] = 0.
    for s in samples:
        a, b = s["source"], s["target"]
        key = [a, s["face"], s["quadrature"]]
        old = previous.get(tuple(key))
        law = search[a][b].get("friction") if b else None
        if not law or s["pressure_Pa"] <= 0:
            if old is not None and b in (None, old["target"]):
                anchors.append([key, dict(old, active=False)])
            continue
        right = skins[b]
        if ("material" in right and old and old["target"]==b and
                right["material"][old["face"]] != right["material"][s["target_face"]]):
            old = None
        if "table" in law:
            from ._partition_friction import local
            law = local(s,skins,law)
        # The first pressed interval also sweeps a finite sliding distance.
        entering = "entry_shape" in s and not (old and old["active"] and old["target"]==b)
        if entering:
            mode = "entry"
            if old and old["target"]==b and law.get("reentry_rate_per_s") is not None:
                # Decay only to entry, then sweep the pressed part of the
                # window. Use the same span pressure for both return maps.
                entry = dict(s,target_shape=s["entry_shape"])
                old, _, _ = _return(entry,right,law,old,state["time_s"])
                mode = "reentered"
            else:
                old = dict(target=b,face=s["target_face"],shape=s["entry_shape"],
                           active=True,elastic_m=[0.,0.])
        memory, force, energy = _return(s, right, law, old, end)
        if entering:
            s["transport"] = mode
        anchors.append([key, memory])
        s["force_N"] = (s["force_N"] + force).tolist()
        work += energy
        if tracking:
            lost = energy*(law.get("wear_m3_J") or 0.)
            s["wear_m3"] = lost
            row = wear.setdefault(tuple(key), [0., 0.])
            row[0] += energy
            row[1] += lost
        j = s["target_face"]
        share = energy*law["heat_to_source"]
        if "heat" in state and energy:
            amounts = heat_history.setdefault(tuple(key),[0.,0.])
            amounts[0] += share
            amounts[1] += energy-share
        for skin, face, shape, reaction, heat in (
                (skins[a], s["face"], np.asarray(s.get("source_shape",TRIANGLE_RULE[s["quadrature"]%3])), force, share),
                (right, j, np.array(s["target_shape"]), -force, energy-share)):
            nodes = skin["rows"][face]
            skin["forces"][nodes] += shape[:, None]*reaction
            skin["power"][nodes] += shape*(heat/dt)
            skin["friction_J"] += heat
        # The penetration lever arm g*n leaves g*n x force. A normal force
        # couple from target shape gradients supplies g*force x n.
        uv = force @ right["dual"][j]
        correction = s.get("lever_gap_m",s["gap_m"])*np.r_[-uv.sum(), uv]
        right["forces"][right["rows"][j]] += correction[:, None]*right["n"][j]
    result = dict(anchors=anchors, cumulative_slip_J=state["cumulative_slip_J"] + work)
    if tracking:
        result["wear"] = [[list(k), v] for k, v in sorted(wear.items())]
    if "heat" in state:
        result["heat"] = [[list(k),v] for k,v in sorted(heat_history.items())]
    return result, work

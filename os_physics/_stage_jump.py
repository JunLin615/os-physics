"""Instantaneous momentum exchange before a commanded interval."""
import numpy as np
from scipy.sparse.linalg import splu
from scipy.optimize import nnls

from . import solid_pulse, stage_stack


def powered(stage):
    motion = stage["motion"]
    if "thermal" not in motion:
        raise ValueError("impact requires stage thermal capacity")
    # Keep the same storage and supply indices across all restart intervals.
    return dict(stage, motion=dict(motion, power_W=motion.get("power_W", 0.)))


def _impact(spec, stops, x, state, free, factor, response, condensed, velocity):
    """Simultaneous frictionless restitution in the coupled mass metric."""
    if set(spec) != {"indices", "restitution", "gap_tolerance_m", "stage_fraction", "weights"}:
        raise ValueError("check impact inputs")
    e, tol, fraction = (float(spec[k]) for k in ("restitution", "gap_tolerance_m", "stage_fraction"))
    weights = stage_stack._numbers(spec["weights"], (len(x),), "impact weights")
    if (not 0 <= e <= 1 or not 0 <= fraction <= 1 or not 0 <= tol < np.inf
            or min(weights) < 0 or abs(weights.sum()-1) > 1e-12):
        raise ValueError("check restitution, gap tolerance, stage fraction and impact weights")
    indices = solid_pulse._indices(spec["indices"], len(stops), "impact indices")
    if not len(indices) or len(set(indices)) != len(indices):
        raise ValueError("give distinct impact indices")
    contact = solid_pulse._Stops(stops, len(x))
    u = stage_stack._numbers(state.get("relative_m", np.zeros_like(x)), x.shape, "relative_m")
    if np.any(abs(contact.depth(u.ravel())[indices]) > tol):
        raise ValueError("impact stop outside gap tolerance")
    G = contact.B[indices][:, free].toarray()
    # A relative normal impulse has zero generalized force on the
    # common rigid coordinates, but accelerates them via inertial coupling.
    H = response[:, :6]
    dv = np.linalg.solve(condensed, -H.T @ G.T)
    du = factor.solve(G.T) - H @ dv
    mobility = G @ du
    incoming = G @ velocity[free]
    try:
        L = np.linalg.cholesky(mobility)
    except np.linalg.LinAlgError as exc:
        raise ValueError("impact requires independent mobile normals") from exc
    # Minimize p' A p/2 - (1+e) v' p over nonnegative p.
    impulses = nnls(L.T, np.linalg.solve(L, (1+e)*incoming))[0]
    outgoing = incoming - mobility @ impulses
    if np.any(outgoing > 1e-11*max(abs(incoming), default=0.)):
        raise ValueError("impact leaves a closing stop, separate the contact events")
    loss = .5*(1-e)*(incoming @ impulses)
    if loss < 0:
        raise ValueError("negative impact dissipation")
    info = dict(contact_N_s=impulses.tolist(), closing_before_m_s=incoming.tolist(),
                closing_after_m_s=outgoing.tolist(), loss_J=float(loss),
                stage_heat_J=float(fraction*loss), mount_heat_J=((1-fraction)*loss*weights).tolist())
    return -dv @ impulses, -du @ impulses, info


def apply(stage, mount, previous, i, index, load, travel_speed=None):
    """Eliminate free solid velocities before the six-axis impulse solve."""
    motion = stage["motion"]
    # Brakes have finite force and therefore zero impulse. Their branch
    # is determined again by stage_motion from the post-jump velocity.
    if previous is None and "initial" not in motion:
        raise ValueError("give explicit initial stage state for first impulse")
    preload = mount.get("preload")
    if isinstance(mount.get("stops"), (dict,str)):
        raise ValueError("impulses require nodal stops, use frozen preload tangents")
    stages = stage["stages"]
    zeros = np.zeros(len(stages))
    matrix = stage_stack._position(stages, zeros, np.array(stage["gravity_m_s2"]),
                                   stage["probes"], stage.get("sight"), (), None,
                                   stage["frame"], zeros, moving=True)[0]
    block = slice(6*i, 6*i+6)
    inertia = matrix[block, block]
    structure = mount["structure"]
    x = np.asarray(structure["nodes_m"], float)
    r = x - stages[i]["centre_m"]
    # Three translations and three infinitesimal rotations about the centre.
    B = np.column_stack([np.broadcast_to(e, r.shape).ravel() for e in np.eye(3)] +
                        [np.cross(e, r).ravel() for e in np.eye(3)])
    temp = np.array(mount["thermal"]["initial_K"])
    model = solid_pulse._model(structure, mount.get("links", ()), x, temp,
                           mount["thermal"]["reference_K"], preload, temp, True)
    M, capacity = model[1], model[5]
    fixed = solid_pulse._indices(load.get("fixed", structure.get("fixed", [])), x.size, "fixed")
    free = np.setdiff1d(np.arange(x.size), fixed)
    if not free.size:
        raise ValueError("need a free solid coordinate")
    saved = mount.get("restart")
    state = saved["state"] if saved else mount.get("initial", {})
    relative = np.array(state.get("velocity_m_s", np.zeros_like(x)), float).ravel()
    if np.any(relative[fixed]):
        raise ValueError("separate a moving restraint capture from an applied impulse")
    nodal = stage_stack._numbers(load.get("impulse_N_s", np.zeros_like(x)),
                                 x.shape, "impulse_N_s").ravel()
    applied = stage_stack._numbers(load.get("impulse_Ns_Nms", np.zeros(6)), (6,), "impulse_Ns_Nms")
    MB = M @ B
    factor = splu(M[free][:, free].tocsc())
    response = factor.solve(np.column_stack([MB, nodal])[free])
    condensed = inertia + B.T @ MB - MB[free].T @ response[:, :6]
    dv = np.linalg.solve(condensed, applied + B.T @ nodal - MB[free].T @ response[:, 6])
    du = np.zeros_like(relative)
    du[free] = response[:, 6] - response[:, :6] @ dv
    external_dv, external_du = dv.copy(), du.copy()
    info = {}
    if "impact" in load:
        if np.any(np.asarray(state.get("relative_m", np.zeros_like(x))).ravel()[fixed]):
            raise ValueError("impact requires seated fixed coordinates")
        stage_change, solid_change, info = _impact(
            load["impact"], mount.get("stops", ()), x, state, free,
            factor, response, condensed, relative+du)
        dv += stage_change
        du[free] += solid_change
        stage = dict(stage, motion=dict(motion, entry_heat_J=info["stage_heat_J"]))
    absolute = B @ dv + du
    reaction = B.T @ (nodal - M @ absolute)

    if previous:
        y = np.array(previous["state"], float)
        velocities = y[len(matrix):2*len(matrix)]
    else:
        velocities = np.array(motion["initial"]["velocity_m_rad_s"], float).ravel()
    axes = np.array([s.get("axis", [0.]*3) for s in stages[:i+1]])
    twist = velocities[block].copy()
    travel = motion["velocity_m_s"][index] if travel_speed is None else travel_speed
    twist[:3] += travel[:i+1] @ axes
    velocities[block] += dv
    updated = dict(state, velocity_m_s=(relative+du).reshape(x.shape).tolist())
    if info:
        start = np.asarray(state.get("temperature_K", temp))
        updated["temperature_K"] = (start + np.asarray(info["mount_heat_J"])/capacity).tolist()
    if previous:
        previous = dict(previous, state=y.tolist())
        updated["speed_m_s"] = (np.asarray(state["speed_m_s"]) + (B @ dv).reshape(x.shape)).tolist()
    else:
        initial = dict(motion["initial"], velocity_m_rad_s=velocities.reshape(-1,6).tolist())
        stage = dict(stage, motion=dict(stage["motion"], initial=initial))
        if info:
            if set(state) - {"relative_m", "velocity_m_s", "temperature_K"}:
                raise ValueError("give relative initial position and velocity")
            updated["speed_m_s"] = (B @ (twist+dv)).reshape(x.shape).tolist()
        else:
            mount = dict(mount, initial=updated)
    if previous or info:
        key = solid_pulse._model_key(structure, mount["thermal"], mount.get("links", ()),
                                     stages[i]["centre_m"], preload, mount.get("sparse_modes"),
                                     mount.get("stops", ()))
        if previous and saved["sha256"] != solid_pulse._digest([key, state]):
            raise ValueError("invalid pre-impulse mount state")
        mount = dict(mount, restart=dict(state=updated, sha256=solid_pulse._digest([key, updated])))
        mount.pop("initial", None)
    mid = twist + .5*dv
    solid_mid = B @ twist + relative + .5*absolute
    work = applied @ (twist+.5*external_dv) + nodal @ (
        B @ (twist+.5*external_dv) + relative + .5*external_du)
    kinetic = mid @ inertia @ dv + solid_mid @ (M @ absolute)
    return stage, mount, previous, dict(
        stage_jump_m_rad_s=dv.tolist(), relative_jump_m_s=du.reshape(x.shape).tolist(),
        on_stage_Ns_Nms=reaction.tolist(), residual_Ns_Nms=(inertia @ dv-applied-reaction).tolist(),
        applied_J=float(work), kinetic_delta_J=float(kinetic), residual_J=float(kinetic-work+info.get("loss_J", 0.)), **info)

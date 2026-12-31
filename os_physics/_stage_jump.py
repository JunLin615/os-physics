"""Instantaneous momentum exchange before a commanded interval."""
import numpy as np
from scipy.sparse.linalg import splu

from . import solid_pulse, stage_stack


def apply(stage, mount, previous, i, index, load):
    """Eliminate free solid velocities before the six-axis impulse solve."""
    motion = stage["motion"]
    if {"brake", "brakes", "pad_brakes"} & motion.keys():
        raise ValueError("impulse requires unconstrained stage velocities")
    if previous is None and "initial" not in motion:
        raise ValueError("give explicit initial stage state for first impulse")
    if mount.get("preload") is not None:
        raise ValueError("impulse currently requires a mount without preload")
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
    M = solid_pulse._model(structure, mount.get("links", ()), x, temp,
                           mount["thermal"]["reference_K"], None, temp, True)[1]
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
    response = splu(M[free][:, free].tocsc()).solve(np.column_stack([MB, nodal])[free])
    condensed = inertia + B.T @ MB - MB[free].T @ response[:, :6]
    dv = np.linalg.solve(condensed, applied + B.T @ nodal - MB[free].T @ response[:, 6])
    du = np.zeros_like(relative)
    du[free] = response[:, 6] - response[:, :6] @ dv
    absolute = B @ dv + du
    reaction = B.T @ (nodal - M @ absolute)

    if previous:
        y = np.array(previous["state"], float)
        velocities = y[len(matrix):2*len(matrix)]
    else:
        velocities = np.array(motion["initial"]["velocity_m_rad_s"], float).ravel()
    axes = np.array([s.get("axis", [0.]*3) for s in stages[:i+1]])
    twist = velocities[block].copy()
    twist[:3] += motion["velocity_m_s"][index][:i+1] @ axes
    velocities[block] += dv
    updated = dict(state, velocity_m_s=(relative+du).reshape(x.shape).tolist())
    if previous:
        previous = dict(previous, state=y.tolist())
        updated["speed_m_s"] = (np.asarray(state["speed_m_s"]) + (B @ dv).reshape(x.shape)).tolist()
        key = solid_pulse._model_key(structure, mount["thermal"], mount.get("links", ()),
                                     stages[i]["centre_m"], None, mount.get("sparse_modes"),
                                     mount.get("stops", ()))
        if saved["sha256"] != solid_pulse._digest([key, state]):
            raise ValueError("invalid pre-impulse mount state")
        mount = dict(mount, restart=dict(state=updated, sha256=solid_pulse._digest([key, updated])))
    else:
        initial = dict(motion["initial"], velocity_m_rad_s=velocities.reshape(-1,6).tolist())
        stage = dict(stage, motion=dict(motion, initial=initial))
        mount = dict(mount, initial=updated)
    mid = twist + .5*dv
    solid_mid = B @ twist + relative + .5*absolute
    work = applied @ mid + nodal @ solid_mid
    kinetic = mid @ inertia @ dv + solid_mid @ (M @ absolute)
    return stage, mount, previous, dict(
        stage_jump_m_rad_s=dv.tolist(), relative_jump_m_s=du.reshape(x.shape).tolist(),
        on_stage_Ns_Nms=reaction.tolist(), residual_Ns_Nms=(inertia @ dv-applied-reaction).tolist(),
        applied_J=float(work), kinetic_delta_J=float(kinetic), residual_J=float(kinetic-work))

"""Quasi-static compliant point contacts for small planar frames."""

import numpy as np

from .frame import _assemble, _array, _indices, _member_results, _section_requests


def _pair(size, node, normal, kn_N_m, kt_N_m, mu, other=None, gap_m=0, preload_N=0):
    ids = _indices([node] if other is None else [node, other], size // 3, "contact nodes")
    if len(ids) == 2 and ids[0] == ids[1]:
        raise ValueError("contact nodes must be distinct")
    nx, ny = _array(normal, (2,), "normal")
    if not np.isclose(np.hypot(nx, ny), 1., rtol=1e-12, atol=0):
        raise ValueError("normal must be a unit vector")
    kn, kt, mu, gap, preload = _array(
        [kn_N_m, kt_N_m, mu, gap_m, preload_N], (5,), "contact properties")
    if min(kn, kt) <= 0 or min(mu, preload, gap) < 0:
        raise ValueError("positive stiffness and nonnegative friction, preload and gap required")
    basis = np.zeros((2, size))
    for i, j in enumerate(ids):
        basis[:, 3*j:3*j+2] = (-1)**i * np.array([[nx, ny], [ny, -nx]])
    return basis, kn, kt, mu, gap - preload/kn


def _evaluate(u, pairs, anchors, stiffness, force):
    residual = stiffness @ u - force
    tangent = stiffness.copy()
    states = []
    for (basis, kn, kt, mu, gap), anchor in zip(pairs, anchors):
        n, t = basis
        dn, dt = basis @ u
        opening = gap + dn
        normal = max(0., -kn * opening)
        trial = kt * (anchor - dt)
        shear = np.clip(trial, -mu * normal, mu * normal)
        if not normal:
            state = "open"
            new_anchor = dt
        else:
            tangent += kn * np.outer(n, n)
            if abs(trial) <= mu * normal:
                state = "stick"
                new_anchor = anchor
                tangent += kt * np.outer(t, t)
            else:
                state = "slip"
                new_anchor = dt + shear / kt
                # Sliding traction also changes when the normal load changes.
                tangent += mu * np.sign(trial) * kn * np.outer(t, n)
        residual -= normal * n + shear * t
        states.append(dict(state=state, normal_N=float(normal), tangent_N=float(shear),
                           effective_gap_m=float(opening), anchor_m=float(new_anchor)))
    return residual, tangent, states


def _named_node(name, resolved):
    if name not in resolved:
        raise ValueError(f"unknown contact anchor {name!r}")
    return resolved[name]["node"]


def _support_step(motion, resolved, free, size):
    if isinstance(motion, dict):
        values = np.zeros(size)
        seen = set()
        for name, value in motion.items():
            node = _named_node(name, resolved)
            if node in seen:
                raise ValueError("specify support motion only once per node")
            seen.add(node)
            values[3*node:3*node+3] = _array(value, (3,), "support motion")
    else:
        values = _array(motion, (size // 3, 3), "support motion").ravel()
    if np.any(values[free] != 0):
        raise ValueError("support motion must be zero on free axes")
    return values


def solve(nodes_m, elements, fixed=(), contacts=(), load_steps=(), gravity_m_s2=(0, 0),
          max_iterations=50, tolerance=1e-8, anchors=None, support_steps_m_rad=None,
          member_forces=False):
    """Solve absolute load steps with optional absolute motion on fixed axes.

    Each support step maps anchor names to [x, y, rz] or lists these values
    for all nodes. Relative contact motion uses the resulting total field.
    A contact can supply preload_steps_N instead of preload_N to change
    its absolute normal spring bias without resetting friction history.
    Request member_forces or specify fibre_y_m on members to recover
    member actions and stresses after each converged load step.
    """
    if not contacts or not load_steps:
        raise ValueError("provide at least one contact and one load step")
    if (type(max_iterations) is not int or max_iterations < 1
            or not np.isfinite(tolerance) or tolerance <= 0):
        raise ValueError("positive integer max_iterations and positive tolerance required")
    if type(member_forces) is not bool:
        raise ValueError("member_forces must be boolean")
    elements, fibres = _section_requests(elements)
    recover = member_forces or any(y is not None for y, _ in fibres)
    K, _, base, free, records, resolved, springs = _assemble(
        nodes_m, elements, fixed, None, gravity_m_s2, anchors)
    if support_steps_m_rad is not None:
        if (not isinstance(support_steps_m_rad, (list, tuple, np.ndarray))
                or (isinstance(support_steps_m_rad, np.ndarray) and support_steps_m_rad.ndim == 0)
                or len(support_steps_m_rad) != len(load_steps)):
            raise ValueError("provide one support motion per load step")
        fixed_ids = np.setdiff1d(np.arange(base.size), free)
    pairs = []
    schedules = {}
    for index, contact in enumerate(contacts):
        pair = dict(contact)
        if "preload_steps_N" in pair:
            if "preload_N" in pair:
                raise ValueError("choose preload_steps_N or preload_N for each contact")
            values = _array(pair.pop("preload_steps_N"), (len(load_steps),), "preload_steps_N")
            if np.any(values < 0):
                raise ValueError("preload_steps_N requires nonnegative spring biases")
            schedules[index] = values
        for key in ("node", "other"):
            if isinstance(pair.get(key), str):
                pair[key] = _named_node(pair[key], resolved)
        pairs.append(_pair(base.size, **pair))
    # Scheduled pairs were assembled with zero bias. Keep the original
    # clearance independent of previously applied preload and relaxation.
    unloaded = pairs.copy()
    u = np.zeros_like(base)
    slip_origins = np.zeros(len(pairs))
    history = []
    for step, loads in enumerate(load_steps):
        for i, values in schedules.items():
            basis, kn, kt, mu, gap = unloaded[i]
            pairs[i] = basis, kn, kt, mu, gap - values[step]/kn
        if support_steps_m_rad is not None:
            motion = _support_step(support_steps_m_rad[step], resolved, free, base.size)
            u[fixed_ids] = motion[fixed_ids]
        if isinstance(loads, dict):
            force = base.copy()
            for name, value in loads.items():
                node = _named_node(name, resolved)
                force[3*node:3*node+3] += _array(value, (3,), "load step")
        else:
            force = base + _array(loads, (len(nodes_m), 3), "load step").ravel()
        failure = (f"contact equilibrium unresolved at step {step}, "
                   "refine load steps and check stiffness ratios or friction")
        for iteration in range(max_iterations + 1):
            res, jac, states = _evaluate(u, pairs, slip_origins, K, force)
            error = np.max(np.abs(res[free]), initial=0.)
            if error <= tolerance:
                break
            if iteration == max_iterations:
                raise RuntimeError(failure)
            try:
                du = np.linalg.solve(jac[np.ix_(free, free)], -res[free])
            except np.linalg.LinAlgError as exc:
                raise RuntimeError(failure) from exc
            for backtrack in range(20):
                trial = u.copy()
                trial[free] += du * 0.5**backtrack
                candidate, _, _ = _evaluate(trial, pairs, slip_origins, K, force)
                if np.max(np.abs(candidate[free])) < error:
                    u = trial
                    break
            else:
                raise RuntimeError(failure)
        # Commit history only at equilibrium. Trial iterates are not loading events.
        for i, values in schedules.items():
            states[i]["preload_N"] = float(values[step])
        slip_origins = [s["anchor_m"] for s in states]
        history.append(dict(displacement_m_rad=u.reshape(-1, 3).tolist(),
                            spring_N_Nm=(-springs*u).reshape(-1, 3).tolist(),
                            reaction_N_Nm=res.reshape(-1, 3).tolist(),
                            contacts=states, iterations=iteration, residual=float(error)))
        if recover:
            history[-1].update(_member_results(nodes_m, elements, fibres, records, gravity_m_s2, u))
    return dict(history=history, anchors=resolved)

"""Incremental operators at a fixed tagged assembly equilibrium."""

from copy import deepcopy

import numpy as np
from scipy.sparse import diags, eye, kron

from . import _sparse, solid, surface_contact
from ._axial_ties import Ties


def from_mount(mount, stage):
    """Export an import_contact equilibrium as inputs for solid_pulse.solve."""
    case = mount["case"]
    if type(stage) is not int or not 0 <= stage < len(mount["result"]["history"]):
        raise ValueError("select a saved preload stage")
    row = mount["result"]["history"][stage]
    thermal = case["thermal"]
    if (
        "capacity_J_m3K" not in thermal
        or set(thermal) & {"coolant_streams", "cavities"}
    ):
        raise ValueError("use a transient mount without coolant streams or cavities")
    s = deepcopy(case["structure"])
    s.pop("gravity_m_s2", None)
    for i, material in enumerate(s["materials"]):
        for name in ("capacity_J_m3K", "conductivity_W_mK"):
            material[name] = thermal[name][i]
    ties = deepcopy(case.get("ties", []))
    for i, tie in enumerate(ties):
        if "core_initial_K" in tie:
            tie["core_initial_K"] = row["structure"]["ties"][i]["core_K"]
    preload = dict(
        stage=stage,
        time_s=row["time_s"],
        patches=case["patches"],
        foundations=case.get("foundations", []),
        joints=case.get("joints", []),
        ties=ties,
        shortening_m=case["steps"][stage].get("shortening_m", [0.0] * len(ties)),
        displacement_m=row["structure"]["displacement_m"],
        stress_Pa=row["structure"]["stress_Pa"],
        **{
            k: row[k]
            for k in ("effective_gap_m", "pressure_Pa", "shear_Pa", "state", "conductance_W_K")
        },
    )
    return deepcopy(
        dict(
            structure=s,
            preload=preload,
            thermal=dict(reference_K=thermal["reference_K"], initial_K=row["temperature_K"],
                         **{k:thermal[k] for k in ("fixed_K","conductivity_law","capacity_law")
                            if thermal.get(k)}),
        )
    )


def tangent(p, s, x, T, T0, reference, sparse=False):
    cells = s["tetrahedra"]
    _, area, normal, params, _, G, _, _ = surface_contact._interfaces(
        x, cells, p["patches"], True, s["frame"]
    )
    kn, kt, mu = params[:3]
    gap = np.array(p["effective_gap_m"])
    shear = np.array(p["shear_Pa"])
    pressure = np.array(p["pressure_Pa"])
    closed = gap < 0
    friction = closed & (mu > 0)
    if np.any(gap == 0) or np.any(
        friction & ((np.array(p["state"]) == "slip") | (np.linalg.norm(shear, axis=1) >= mu * pressure))
    ):
        raise ValueError("cannot linearize touching or sliding samples")
    nn = normal[:, :, None] * normal[:, None, :]
    D = (kn * closed)[:, None, None] * nn + (kt * friction)[:, None, None] * (np.eye(3) - nn)
    B = kron(G, eye(3), format="csr")
    block = _sparse.matrix(np.arange(B.shape[0]).reshape(-1, 3), area[:, None, None] * D, B.shape[0])
    K = B.T @ block @ B
    if p["foundations"]:
        K += solid._foundation(x, np.asarray(cells), None, p["foundations"], x.size)
    K, bonds = surface_contact._bonded_stiffness(K, x, s, p["joints"], {})
    H = G.T @ diags(p["conductance_W_K"]) @ G
    for jump, weights, _, h, _ in bonds:
        H += jump.T @ diags(weights * h) @ jump
    ties = Ties(x, cells, p["ties"], True)
    ties.set_shortening(p["shortening_m"])
    ties.expand(T0, reference)
    u0 = np.asarray(p["displacement_m"])
    extension = ties.B @ u0.ravel() + ties.shortening
    active = p.get("_active_axial", False)
    if not active and (ties.guides or ties.cores):
        raise ValueError("radial guides and core temperatures require stops=dict(preload_faces=True)")
    if not active and np.any(extension == 0):
        raise ValueError("cannot linearize zero extension tie")
    # Active ties retain thermal and inertial operators only. Axial
    # supplies their full mechanical law and the preload subtraction.
    k = np.zeros_like(ties.k) if active else ties.k*(extension > 0)
    H += ties.conduction(len(x))
    ties.set_shortening([0.0] * len(k))
    ties.expand(T - T0, 0.0)
    R = -ties.B.T @ (k * ties.shortening)
    stiffness = K if sparse else K.toarray()

    def evaluate(u):
        jump = (B @ u).reshape(-1, 3)
        dg = np.sum(jump * normal, axis=1)
        trial = pressure - closed * kn * dg
        traction = shear - (friction * kt)[:, None] * (jump - dg[:, None] * normal)
        opening = np.flatnonzero((gap + dg) * gap <= 0).tolist()
        sliding = np.flatnonzero(friction & (np.linalg.norm(traction, axis=1) >= mu * trial)).tolist()
        change = ties.B @ u + ties.shortening
        switching = ([] if active else
                     np.flatnonzero(extension * (extension + change) <= 0).tolist())
        energy = 0.5 * u @ stiffness @ u + 0.5 * k @ change**2
        return energy, dict(
            contact_switch=opening,
            friction_limit=sliding,
            tie_switch=switching,
            within=not (opening or sliding or switching),
        )

    tie_K = ties.B.T @ diags(k) @ ties.B
    return (
        stiffness + (tie_K if sparse else tie_K.toarray()),
        R,
        H if sparse else H.toarray(),
        ties.mass,
        ties.capacity,
        evaluate,
    )

"""Small increments on a frozen tagged contact equilibrium."""
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import diags, eye, kron

from . import _sparse, solid, solid_modes, surface_contact
from ._axial_ties import Ties


def solve(case, result, *, stage, count):
    history = result["history"]
    if type(stage) is not int or not 0 <= stage < len(history):
        raise ValueError("choose a zero-based vibration stage in the equilibrium history")
    row = history[stage]
    s = case["structure"]
    x = np.asarray(s["nodes_m"])
    cells = s["tetrahedra"]
    materials = [dict(m) for m in s["materials"]]
    for m in materials:
        solid._expansion(m)
    K, M, mass = solid_modes._assemble(x, cells, materials, s["material_ids"])
    free = np.setdiff1d(np.arange(x.size), s["fixed"]).astype(int)
    if type(count) is not int or not 1 <= count <= len(free):
        raise ValueError("use a positive vibration count up to the free DOF count")
    if "foundations" in case:
        springs = solid._foundation(x, np.asarray(cells), None, case["foundations"], x.size)
        K += springs
    coupled = "thermal" in case
    _, area, normal, params, _, G, _, _ = surface_contact._interfaces(
        x, cells, case["patches"], coupled, s["frame"])
    kn, kt, mu = params[:3]
    gap = np.asarray(row["effective_gap_m"])
    shear = np.asarray(row["shear_Pa"])
    margin = mu*row["pressure_Pa"]-np.linalg.norm(shear, axis=1)
    closed = gap < 0
    friction = closed & (mu > 0)
    limiting = friction & ((np.asarray(row["state"]) == "slip") | (margin <= 0))
    ties = case.get("ties", [])
    links = Ties(x, cells, ties, coupled)
    extension = np.asarray(case["steps"][stage].get("shortening_m", [0.]*len(ties))) + np.array([
        t["separation_change_m"]-t.get("expansion_m", 0.) for t in row["structure"].get("ties", [])])
    blocked = dict(touch_samples=np.flatnonzero(gap == 0).tolist(),
                   friction_limit_samples=np.flatnonzero(limiting).tolist(),
                   zero_extension_ties=np.flatnonzero(extension == 0).tolist())
    report = dict(stage=stage, frame=s["frame"], mass_kg=mass, blocked=blocked,
                  closed=closed.tolist(), sticking=(friction & ~limiting).tolist(),
                  friction_margin_Pa=margin.tolist(), tie_extension_m=extension.tolist(),
                  linearizable=not any(blocked.values()))
    if not report["linearizable"]:
        return report

    # A frictionless patch never supplies incremental shear stiffness, even
    # when its zero shear trial was classified as sticking in equilibrium.
    B = kron(G, eye(3), format="csr")
    nn = normal[:, :, None]*normal[:, None, :]
    tangent = (kn*closed)[:, None, None]*nn + (kt*friction)[:, None, None]*(np.eye(3)-nn)
    ids = np.arange(B.shape[0]).reshape(-1, 3)
    D = _sparse.matrix(ids, area[:, None, None]*tangent, B.shape[0])
    K += B.T @ D @ B
    if ties:
        K += links.B.T @ diags(links.k*(extension > 0)) @ links.B
    w2, modes = eigh(K[free][:, free].toarray(), M[free][:, free].toarray())
    if w2[0] <= 0:
        raise ValueError("check support stiffness and constraints for nonpositive vibration modes")
    solid_modes._check_count(count, w2)
    phi = np.zeros((x.size, count))
    phi[free] = modes[:, :count]
    residual = K @ phi - (M @ phi)*w2[:count]
    report.update(frequency_Hz=(np.sqrt(w2[:count])/(2*np.pi)).tolist(),
                  mass_normalized_modes=phi.T.reshape(count, -1, 3).tolist(),
                  max_free_residual=np.max(abs(residual[free]), axis=0).tolist())
    return report

"""Local complex compliance and bulk-loss sensitivity of loaded fixture subspaces."""
import argparse
import json

import numpy as np
from scipy.sparse.linalg import splu

from .fixture_damping import fit
from .fixture_live import study
from .fixture_transfer import SIZE


def response(omega, bulk, rows, frequencies, alpha, beta):
    """Mass-normalized block. Drive along sensor zero, use exp(+i wt)."""
    omega, bulk, rows, frequencies = map(
        lambda x: np.asarray(x, float), (omega, bulk, rows, frequencies))
    n = omega.size
    if (not n or omega.shape != (n,) or bulk.shape != (n, n)
            or rows.ndim != 2 or rows.shape[1] != n or not len(rows)
            or frequencies.ndim != 1 or not frequencies.size
            or not all(np.isfinite(x).all() for x in (omega, bulk, rows, frequencies))
            or np.any(omega <= 0.) or np.any(frequencies < 0.)
            or not (0. <= alpha < np.inf and 0. <= beta < np.inf)):
        raise ValueError("expected positive modes, finite sampling rows and nonnegative loss and Hz")
    identity = np.eye(n)
    drag = alpha*identity + beta*bulk
    values, derivatives = [], []
    for w in 2*np.pi*frequencies:
        pencil = np.diag(omega**2-w**2)+1j*w*drag
        try:
            q = np.linalg.solve(pencil, rows[0])
            # Columns differentiate fractional changes, including off-diagonal loss.
            rhs = -1j*w*np.column_stack((alpha*q, beta*(bulk @ q)))
            dq = np.linalg.solve(pencil, rhs)
        except np.linalg.LinAlgError:
            return dict(unresolved="singular reduced pencil", frequency_Hz=w/(2*np.pi))
        values.append(rows @ q)
        derivatives.append(rows @ dq)
    return _report(values, derivatives)


def _report(values, derivatives):
    values, derivatives = np.array(values), np.array(derivatives)
    stacked = derivatives.reshape(-1, 2)
    singular = np.linalg.svd(np.vstack((stacked.real, stacked.imag)), compute_uv=False)
    return dict(real_m_N=values.real.tolist(), imag_m_N=values.imag.tolist(),
                sensitivity_real_m_N=derivatives.real.tolist(),
                sensitivity_imag_m_N=derivatives.imag.tolist(),
                sensitivity_singular_m_N=singular.tolist())


def footprints(field, rectangles):
    """Normalized top-surface P2 traces for grid-aligned rectangles in metres."""
    from itertools import combinations

    from .fixture_transfer import mesh, reverse_layers

    counts = field["counts"]
    cells = np.asarray(mesh(counts, SIZE, "bench")["tetrahedra"])
    if field["reverse_z"]:
        cells = reverse_layers(counts)[cells]
    xyz = np.asarray(field["nodes"])
    edges = {tuple(sorted(e)): i+len(xyz) for i, e in enumerate(field["edges"])}
    weights = np.zeros((len(rectangles), len(xyz)+len(edges)))
    for face in combinations(range(4), 3):
        ids = cells[:, face]
        ids = ids[np.all(xyz[ids, 2] == SIZE[2], axis=1)]
        xy = xyz[ids, :2]
        for k, (x0, x1, y0, y1) in enumerate(rectangles):
            inside = (xy >= [x0, y0]) & (xy <= [x1, y1])
            for tri in ids[inside.all(axis=(1, 2))]:
                for edge in combinations(tri, 2):
                    weights[k, edges[tuple(sorted(edge))]] += 1
    # Equal-area triangles. Vertex shape integrals vanish, each edge
    # midpoint gets one third of triangle area, including shared edges.
    weights *= SIZE[0]*SIZE[1]/(6*counts[0]*counts[1])
    area = np.array([(x1-x0)*(y1-y0) for x0, x1, y0, y1 in rectangles])
    if min(area) <= 0. or not np.allclose(weights.sum(axis=1), area, atol=0., rtol=1.e-12):
        raise ValueError("expected fully covered grid-aligned top rectangles")
    return weights/area[:, None]


def direct(field, dofs, frequencies, alpha, beta, *, footprints_z=None, solutions=None):
    """Solve the complete constrained tangent and its two derivative systems."""
    mass, bulk = field["mass_free"], field["bulk_free"]
    stiffness = field["tangent_free"]
    free = np.arange(field["vectors"].shape[0])[field["free"]]
    if footprints_z is None:
        obs = (np.asarray(dofs)[:, None] == free).astype(float)
    else:
        full = np.zeros((len(footprints_z), field["vectors"].shape[0]))
        full[:, 2::3] = footprints_z
        obs = full[:, free]
    if not np.allclose(obs.sum(axis=1), 1., atol=1.e-14, rtol=0.):
        raise ValueError("expected free sensor DOFs")
    values, derivatives, residuals = [], [], []
    for w in 2*np.pi*np.asarray(frequencies):
        pencil = stiffness-w**2*mass+1j*w*(alpha*mass+beta*bulk)
        try:
            factor = splu(pencil.tocsc())
        except RuntimeError as exc:
            return dict(unresolved=str(exc), frequency_Hz=w/(2*np.pi))
        q = factor.solve(obs[0])
        if solutions is not None:
            solutions.append(q)
        rhs = -1j*w*np.column_stack((alpha*(mass @ q), beta*(bulk @ q)))
        dq = factor.solve(rhs)
        del factor
        values.append(obs @ q)
        derivatives.append(obs @ dq)
        residuals.append(np.linalg.norm(pencil @ q-obs[0]))
    return dict(_report(values, derivatives), residual_N=residuals, free_count=len(free))


def compare(counts, frequencies, alpha, beta, reverse_z=False, full=False, patches=False):
    if not counts or min(counts) < 2:
        raise ValueError("expected at least two modes per block")
    stations = np.array([[1., 0., 1.], [1., 1., 1.], [.5, .5, 1.]])*SIZE
    result = dict(points_m=stations.tolist(), frequency_Hz=list(frequencies),
                  alpha_per_s=alpha, beta_s=beta, reverse_z=reverse_z)
    for factor, name in ((1, "base"), (2, "refined")):
        run = study("P1", 2, 2, factor, factor, reverse_z=reverse_z, trilinear=True,
                    heater_W=1.e-5, include_temperature=True, cut_order=12)
        field = {}
        modes = fit(run, [1, 2], [0., 0.], max(counts), shapes=field)
        if not field:
            result[name] = modes
            continue
        ids = [np.linalg.norm(field["nodes"]-point, axis=1).argmin() for point in stations]
        if np.max(abs(np.asarray(field["nodes"])[ids]-stations)) > 1.e-14:
            raise ValueError("sensor missing from mesh")
        weights = None
        if patches:
            result.pop("points_m", None)
            result["top_rectangles_m"] = [[.018, .020, 0., .004], [.018, .020, .004, .008],
                                          [.008, .012, 0., .008]]
            weights = footprints(field, result["top_rectangles_m"])
            rows = weights @ field["vectors"][2::3]
        else:
            rows = field["vectors"][3*np.array(ids)+2]
        blocks = [dict(count=k, **response(field["omega"][:k], field["bulk_modal"][:k, :k],
                                           rows[:, :k], frequencies, alpha, beta)) for k in counts]
        result[name] = dict(blocks=blocks, modal_Hz=modes["frequency_Hz"],
                            residual=modes["relative_modal_residual"])
        if full:
            reference = direct(field, 3*np.array(ids)+2, frequencies, alpha, beta,
                               footprints_z=weights)
            result[name]["direct"] = reference
            for block in blocks:
                if "unresolved" not in reference and "unresolved" not in block:
                    error = np.hypot(*(np.array(block[key])-reference[key]
                                       for key in ("real_m_N", "imag_m_N")))
                    block["absolute_error_m_N"] = error.tolist()
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts", type=int, nargs="+", default=[6, 12])
    p.add_argument("--frequencies", type=float, nargs="+", required=True)
    p.add_argument("--alpha", type=float, required=True)
    p.add_argument("--beta", type=float, required=True)
    p.add_argument("--patches", action="store_true")
    p.add_argument("--full", action="store_true")
    p.add_argument("--reverse-z", action="store_true")
    print(json.dumps(compare(**vars(p.parse_args())), allow_nan=False))

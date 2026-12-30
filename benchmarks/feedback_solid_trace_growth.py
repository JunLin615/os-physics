"""Moving thermal growth using the trace of temperature and motion on lit nodes."""
import argparse
import json

import numpy as np
from scipy.linalg import eig

from os_physics import transfer
from .feedback_solid import absorb, illuminate
from .feedback_solid_branches import setup
from .feedback_solid_modes import compliance
from .feedback_solid_moving_search import search


def trace_basis(active, R):
    # A temperature increment orthogonal to these rows leaves the illuminated
    # nodal temperatures and all three displacement components unchanged.
    rows = np.vstack([np.eye(R.shape[-1])[active], R.reshape(-1, R.shape[-1])])
    norms = np.linalg.norm(rows, axis=1)
    # Keep even dependent directions in a completed thin QR basis.
    scaled = rows[norms > 0]/norms[norms > 0, None]
    return np.linalg.qr(scaled.T, mode="reduced")[0]


def transient_model(result, *, case=None, lighting=illuminate):
    order = result["order"]
    case, _, _, _, _, active, _, H, C, free = setup(result["n"], result["depth"], order, case=case)
    body = case["structure"]
    nodes = free[active]
    if not np.array_equal(nodes, result["active_nodes"]):
        raise ValueError("different illuminated support")
    R = compliance(body, free)
    basis = trace_basis(active, R[nodes])
    outside = np.ones(len(R), dtype=bool)
    outside[nodes] = False

    def heat(d):
        T = np.full(len(R), 300.)
        T[free] += d
        _, points, w, a, samples = lighting(case, R @ d, T, result["incident_W"], order=order)
        if not points:
            raise ValueError("beam missed")
        ids, b, report = transfer._project(points, body["nodes_m"], case["triangles"], 1e-9)
        if report["uncovered_indices"] or outside[ids].any():
            raise ValueError("uncovered or changed beam support")
        load = np.zeros(len(R))
        np.add.at(load, ids, absorb(w, a, samples)[:, None]*b)
        return load[free]

    return H, C, free, heat, basis


def rates(result, steps=(.001, .0001), *, case=None, lighting=illuminate, sectors=None):
    H, C, free, heat, basis = transient_model(result, case=case, lighting=lighting)
    rows = []
    for i, state in enumerate(result["candidates"]):
        d = np.array(state["temperature_K"])[free]-300.
        row = dict(candidate=i, peak_K=state["peak_K"], rates=[])
        rows.append(row)
        try:
            load = heat(d)
            row["residual_W"] = float(abs(H @ d-load).max())
            if row["residual_W"] > 1e-9:
                raise ValueError("candidate heat imbalance")
            for h in steps:
                if not 0 < h < 1:
                    raise ValueError("use an increment between 0 and 1 K")

                def action(v):
                    return (heat(d+h*v)-heat(d-h*v))/(2*h)

                A = np.column_stack([action(v) for v in basis.T]) @ basis.T
                values, modes = eig(A-H, C)
                lead = int(np.argmax(values.real))
                rate, v = values[lead], modes[:, lead]
                # Independently reclip along the computed mode to check
                # the chain rule, including any missing support contribution.
                direct = action(v.real)
                if rate.imag != 0.:
                    direct = direct+1j*action(v.imag)
                residual = np.linalg.norm(direct-H @ v-rate*(C @ v))
                row["rates"].append(dict(step_K=h, real_per_s=float(rate.real),
                                         imag_per_s=float(rate.imag),
                                         direct_residual_W_K=float(residual)))
                # At fixed geometry and temperature the optical load scales
                # with incident power. Geometry feedback is already in A.
                entry = row["rates"][-1]
                if sectors is not None:
                    entry["sectors"] = sectors(A-H, C, H, action)
                try:
                    rhs = load/result["incident_W"]
                    tangent = np.linalg.solve(H-A, rhs)
                    norm = np.linalg.norm(tangent)
                    if not 0 < norm < np.inf:
                        raise ValueError("unresolved power direction")
                    check = H @ tangent-rhs-norm*action(tangent/norm)
                    index = int(np.argmax(d))
                    entry.update(peak_node=int(free[index]),
                                 node_slope_K_W=float(tangent[index]),
                                 tangent_residual_W_W=float(np.linalg.norm(check)),
                                 condition_2=float(np.linalg.cond(H-A)))
                except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
                    entry["tangent_unresolved"] = str(exc)
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
    return dict(free=len(free), directions=basis.shape[1], candidates=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, nargs="+", default=[4, 6, 8])
    p.add_argument("--depth", type=int, default=4)
    p.add_argument("--order", type=int, default=3)
    p.add_argument("--watts", type=float, default=3.4777366)
    p.add_argument("--rises", type=float, nargs="+", default=[7., 11., 17.])
    args = p.parse_args()
    for n in args.n:
        row = dict(vars(args), n=n)
        try:
            result = search(n, args.depth, args.order, args.watts, args.rises)
            row.update(trials=result["trials"], **rates(result))
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
        print(json.dumps(row, allow_nan=False), flush=True)

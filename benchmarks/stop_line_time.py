"""Bound the rebalanced pressure error for the symmetric reversing coupon."""
import argparse
import json

import numpy as np

from benchmarks.stop_line import peak_case
from os_physics import solve, solid


def guided_case(axial, width, layers, skew_nm, load_N, guide_N_m3=None, band="full"):
    """Replace prescribed transverse motion with a spring to the same backing."""
    s = peak_case(axial, width, layers, skew_nm, load_N, (1, 1), None)
    if band not in ("full", "lower", "upper") or (band != "full" and (layers % 2 or guide_N_m3 is None)):
        raise ValueError("a half guide requires spring stiffness and an even layer count")
    if guide_N_m3 is not None:
        xyz = np.asarray(s["nodes_m"])
        faces = s["stops"][0]["faces"]
        if band != "full":
            sign = 1 if band == "upper" else -1
            faces = [f for f in faces if sign*(xyz[f, 2].mean()-.005) > 0.]
        nodes = set(np.ravel(faces))
        offsets = [[i//3, x] for i, x in s.pop("prescribed_m") if i//3 in nodes]
        s["foundations"] = [dict(faces=faces, stiffness_N_m3=guide_N_m3,
                                 direction=[0,1,0], travel_m=offsets)]
        s["metadata"].update(guide_N_m3=guide_N_m3, band=band)
    return s


def history(axial=2, width=1, layers=1, skew_nm=-.25, panels=32, load_N=.5, skew_error_nm=None,
            guide_N_m3=None, band="full"):
    if type(panels) is not int or panels < 1:
        raise ValueError("positive integer panels required")
    s = guided_case(axial, width, layers, skew_nm, load_N, guide_N_m3, band)
    stop, = s["stops"]
    normal = np.array(stop["normal"])/np.linalg.norm(stop["normal"])
    xyz = np.asarray(s["nodes_m"])
    ids, faces = np.unique(stop["faces"], return_inverse=True)
    faces = faces.reshape(-1, 3)
    # Outside ±0.5 s the detached penetration decays further at all
    # vertices. Only use this window if its boundary is already open.
    free_case = dict(s, delta_K=[4.875]*len(xyz))
    del free_case["stops"]
    u = np.array(solve(free_case)["displacement_m"])
    extra = {}
    if skew_error_nm is not None:
        if not np.isfinite(skew_error_nm) or skew_error_nm < 0:
            raise ValueError("nonnegative finite skew error required")
        perturbation = guided_case(axial, width, layers, skew_error_nm, 0., guide_N_m3, band)
        del perturbation["stops"]
        perturbation["delta_K"] = [0.]*len(xyz)
        change = np.array(solve(perturbation)["displacement_m"])[ids] @ normal
        extra.update(detached_change_m=change.tolist(), change_range=[-1., 1.])
    else:
        change = 0.
    if (u[ids] @ normal+abs(change)).max() > stop["gap_m"]:
        raise ValueError("pulse extends outside the half-second window")

    material = dict(s["materials"][0])
    solid._expansion(material)
    constrained = s["fixed"]+list(dict(s.get("prescribed_m", ())))
    _, k, _, free, _, _ = solid._assemble(
        xyz, s["tetrahedra"], [material], s["material_ids"], constrained, s["frame"])
    if guide_N_m3 is not None:
        spring = dict(s["foundations"][0])
        del spring["travel_m"]  # the backing load does not enter the tangent
        k = k + solid._foundation(xyz, s["tetrahedra"], None, [spring], k.shape[0])
    compliance = abs(np.linalg.inv(k[free][:, free].toarray())).sum()
    times = np.linspace(0., .5, panels+1)
    history, residuals = [], []
    for time in times:
        s["delta_K"] = [float(4.375+time)]*len(xyz)
        result = solve(s)
        u = np.array(result["displacement_m"])
        history.append((u[ids] @ normal-stop["gap_m"]).tolist())
        residuals.append(float(compliance*result["residual_N"]**2))
    return dict(kind="stop_chord", nodes_m=xyz[ids].tolist(), faces=faces.tolist(),
                stiffness_N_m3=stop["stiffness_N_m3"], times_s=times.tolist(),
                penetration_m=history, residual_compliance_J=residuals,
                time_curvature=[1/(2*i+1) for i in range(panels)],
                **extra, metadata=dict(source="Synthetic positive half pulse, times relative to crest",
                              shape=[axial, width, layers], skew_nm=skew_nm, load_N=load_N,
                              skew_error_nm=skew_error_nm, guide_N_m3=guide_N_m3, band=band))


def study(*args, **kwargs):
    data = history(*args, **kwargs)
    out = solve(data)
    center = out["impulse_center_m"]
    return dict(**data["metadata"], panels=len(data["times_s"])-1,
                full_impulse_N_s=[2*v for v in out["impulse_N_s"]],
                offset_m=None if center is None else [v-.005 for v in center[2]],
                full_error_N_s=2*out["impulse_error_N_s"],
                max_residual_compliance_J=max(data["residual_compliance_J"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shape", nargs=3, type=int, default=[2, 1, 1])
    parser.add_argument("--skew-nm", type=float, default=-.25)
    parser.add_argument("--panels", type=int, default=32)
    parser.add_argument("--skew-error-nm", type=float)
    parser.add_argument("--guide", type=float, help="guide stiffness per area in N/m³")
    parser.add_argument("--band", choices=["lower", "upper", "full"], default="full")
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    run = history if args.emit else study
    print(json.dumps(run(*args.shape, args.skew_nm, args.panels, skew_error_nm=args.skew_error_nm,
                         guide_N_m3=args.guide, band=args.band), allow_nan=False))

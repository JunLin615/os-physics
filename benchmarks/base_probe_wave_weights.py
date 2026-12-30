"""Can an unknown positive footprint hide the used eighth-pulse error?"""
import argparse
import json

import numpy as np

from os_physics.project import run
from .base_probe_wave_drag import POINT, modes, request
from .base_probe_wave_locus import minimum, polygons


def study(n=12, k=2, mirror="", y_mm=24., z_mm=4., tolerance_nm=.002, limit=80):
    if not 0 < tolerance_nm < np.inf or type(limit) is not int or limit < 1:
        raise ValueError("positive tolerance and integer budget required")
    pieces, margin = polygons(n, k, mirror, y_mm, z_mm)
    points, values = [np.concatenate(x) for x in zip(*pieces, strict=True)]
    normalized = (points-POINT[1:])/(np.array([y_mm, z_mm])*.001)
    out = dict(cells=[n, k, k], mirror_axes=mirror, half_width_mm=[y_mm, z_mm])
    for label, constraint in (("free", None), ("centred", normalized)):
        lo, hi, w, iterations = minimum(values, max(0., tolerance_nm-2*margin), limit, constraint)
        error = np.einsum("v,vgi->gi", w, values)
        out[label] = dict(minimum_peak_nm=[float(max(0., lo-margin)), float(hi+margin)],
                          iterations=iterations, resolved=bool(hi-lo+2*margin <= tolerance_nm),
                          centroid_m=(w @ points).tolist(), gate_errors_nm=error.tolist(),
                          witness_yz_m=points[w > 0].tolist(), weights=w[w > 0].tolist())
    return out


def pair_request():
    """Fixed post hoc pair of 2 mm squares in the 48 by 8 mm region."""
    data = request(26)
    centres = [[.12, .080, .084], [.12, .126, .078]]
    data["relative_probes"] = {
        f"{j}{k}": dict(spec, point_m=p) for j, p in enumerate(centres)
        for k, spec in data["relative_probes"].items()}
    return data


def pair():
    data = pair_request()
    result = run(data, "base_history")["relative_probes"]
    readings = []
    weights = [.707, .293]
    for name in (f"{j}{k}" for j in range(2) for k in "xyz"):
        candidate, = result[name]["candidates"]
        triangle = np.asarray(data["structure"]["nodes_m"])[candidate["vertices"], 1:]
        gradient = np.linalg.inv(np.column_stack((triangle, np.ones(3))))[:2]
        if np.any(candidate["weights"] < .001*abs(gradient).sum(axis=0)):
            raise ArithmeticError("square extends beyond affine interpolation")
        readings.append(candidate["predicted_m"])
    mean = np.einsum("i,ijg->gj", weights, np.array(readings).reshape(2, 3, -1))
    reference, tail = modes()
    norms = np.linalg.norm(mean-reference, axis=1)*1e9
    return dict(weights=weights, width_m=.002, gate_norm_nm=norms.tolist(),
                modal_margin_nm=float(np.linalg.norm(tail)*1e9))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=12)
    parser.add_argument("--k", type=int, default=2)
    parser.add_argument("--mirror", default="")
    parser.add_argument("--y-mm", type=float, default=24.)
    parser.add_argument("--z-mm", type=float, default=4.)
    parser.add_argument("--tolerance-nm", type=float, default=.002)
    parser.add_argument("--limit", type=int, default=80)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--emit-pair", action="store_true")
    group.add_argument("--pair", action="store_true")
    options = vars(parser.parse_args())
    emit, direct = options.pop("emit_pair"), options.pop("pair")
    result = pair_request() if emit else pair() if direct else study(**options)
    print(json.dumps(result, allow_nan=False))

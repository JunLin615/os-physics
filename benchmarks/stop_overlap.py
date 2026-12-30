"""Two independent bars under one sampled stop with overlapping pressure windows."""
import argparse
from copy import deepcopy
from fractions import Fraction as Q
import json

from benchmarks.stop_hidden import setup
from os_physics import solve


def pair(panels, split=False):
    case, ref = setup(1)
    # Duplicate the compiled mesh, supports and controls, but retain one
    # stop group. Its two disjoint faces share a gap and spring density.
    data = solve(case)["case"]
    data["metadata"]["source"] = "synthetic thermal expansion reversal on two independent bars"
    s = data["structure"]
    n = len(s["nodes_m"])
    s["nodes_m"] += [[x, y+.02, z] for x, y, z in s["nodes_m"]]
    s["tetrahedra"] += [[i+n for i in cell] for cell in s["tetrahedra"]]
    s["fixed"] += [i+3*n for i in s["fixed"]]
    s["prescribed_m"] += [[i+3*n, v] for i, v in s["prescribed_m"]]
    s["loads_N"] *= 2
    s["material_ids"] += [1]*len(s["material_ids"])
    stop, = s["stops"]
    stop["faces"] += [[i+n for i in face] for face in stop["faces"]]
    # Choose curvature to preserve the same half width and offset.
    a, b, h = Q(35, 8), Q(37, 8), Q(1, 4)
    ratio = (a*a-h*h)/(b*b-h*h)
    material = deepcopy(s["materials"][0])
    material["principal_expansion"]["alpha_per_K"][0] = float(b*ratio*Q(4, 10**6))
    material["alpha_law"]["slope_per_K2"][0] = -float(ratio*Q(4, 10**6))
    s["materials"].append(material)
    for key in ("conductivity_W_mK", "capacity_J_m3K", "initial_K"):
        data[key] *= 2
    times = [0, 4.375, 4.625, 10] if split else [0, 10]
    data.update(times_s=times, snapshot_indices=[0, len(times)-1],
                fixed_K={str(i): [300+t for t in times] for i in range(2*n)})
    data["stop_crossings"]["readout"].update(free_peak=True, window_panels=panels)
    return data, ref["impulse_N_s"]*float(1+ratio)


def study(panels, split=False, cut_s=None):
    data, exact = pair(panels, split)
    if cut_s is not None:
        data["stop_crossings"]["readout"]["window_cut_s"] = cut_s
    row = solve(data)["stop_crossings"]["readout"]
    return dict(panels=panels, split=split, cut_s=cut_s, reference_N_s=exact, gauss_N_s=row["gauss_N_s"],
                bias_N_s=row["gauss_N_s"]-exact, windows_s=[
                    r["window_s"] for step in row["intervals"] for r in step["candidate_windows"]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panels", type=int, nargs="+", default=[1, 2, 3, 4])
    args = parser.parse_args()
    for n in args.panels:
        print(json.dumps(study(n), allow_nan=False))
    print(json.dumps(study(1, True), allow_nan=False))
    print(json.dumps(study(1, cut_s=1.e-8), allow_nan=False))

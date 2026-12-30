"""Exact area error for a fixed triangular bottom temperature and nested Q1 traces."""
import argparse
import json

import numpy as np

from .fixture_cuts import quadrature
from .fixture_feedback import _shoe_readout, study, trace_basis
from .fixture_transfer import GAP, SIZE, _mechanical, _shoe, basis, mesh


def exact(corners, ratio):
    """Q1 minus P1 for equal rectangles split from lower left to upper right."""
    values = np.asarray(corners, float)
    if (values.ndim != 2 or min(values.shape) < 2 or not np.isfinite(values).all()
            or type(ratio) is not int or ratio < 1):
        raise ValueError("expected finite rectangular nodal values and positive integer ratio")
    cross = np.diff(np.diff(values, axis=0), axis=1)
    return dict(mean_K=-cross.mean()/(12*ratio**2),
                rms_K=np.sqrt(np.mean(cross**2)/(90*ratio**3)),
                max_abs_K=np.max(abs(cross))/(4*ratio))


def frozen(run, ratios=(1, 2, 4)):
    """Hold both P1 and the corresponding shoe pressure fixed through refinement."""
    if not ratios or any(type(m) is not int or m < 1 for m in ratios):
        raise ValueError("expected positive integer refinement ratios")
    if "unresolved" in run:
        return dict(unresolved=run["unresolved"])
    if run["method"] != "P1" or run.get("mechanical_temperature") != "Q1":
        raise ValueError("expected P1 thermal source and Q1 mechanical temperature")
    counts, solid = run["thermal"], run["mechanical"]
    plane, mechanical_plane = counts[0]//10, solid[0]//10
    xyz = np.array(mesh(solid, SIZE, "bench")["nodes_m"])
    T = np.array(run["thermal_delta_K"])
    corners = T.reshape(tuple(np.array(counts)+1), order="F")[-plane-1:, :, 0]
    motion = {}
    tilt = _mechanical("P1", basis(xyz, counts, "P1") @ T,
                       dict(plane=mechanical_plane, layers=solid[2], gap_nm=GAP),
                       run["depth"], trace=motion, reverse_z=run["reverse_z"], trilinear=True)
    grid = _shoe(xyz, motion, mechanical_plane)
    rows = []
    for m in ratios:
        base, area, shoe, force = quadrature(grid, "P1", plane*m, 12)
        keep = base[:, 0] > .9*SIZE[0]
        w = area[keep]/area[keep].sum()
        locations = np.vstack([base[keep], shoe])
        G = _shoe_readout(locations, *trace_basis(counts, plane*m))
        error = (G-basis(locations, counts, "P1")) @ T
        e, patch = error[:len(w)], error[len(w):]
        formula = exact(corners, m)
        rows.append(dict(ratio=m, exact=formula, mean_K=w @ e, rms_K=np.sqrt(w @ (e*e)),
                         extra_change_W=.4*(force @ patch),
                         bound_W=.4*force.sum()*formula["max_abs_K"]))
    return dict(rows=rows, tilt_change_nrad=tilt-run["history"][-1]["tilt_nrad"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reverse-z", action="store_true")
    parser.add_argument("--ratios", type=int, nargs="+", default=[1, 2, 4])
    args = parser.parse_args()
    source = study("P1", 4, 8, 1, 4, trilinear=True, reverse_z=args.reverse_z,
                   heater_W=1.e-5, include_temperature=True,
                   initial_delta_K=np.full(41*9*9, .1))
    print(json.dumps(frozen(source, args.ratios), allow_nan=False))

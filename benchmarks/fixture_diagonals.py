"""Freeze a trilinear temperature while changing the P2 fixture diagonal."""
import argparse
import json

import numpy as np

from os_physics.mesh import solve as mesh

from .fixture_feedback import _reflected_path
from .fixture_flux import _tetra
from .fixture_local import stress_path
from .fixture_transfer import GAP, SIZE, _mechanical, reverse_layers


def volume_mean(counts, field, trilinear, reverse):
    """Average over equal-volume cells using exact element moments."""
    if trilinear:
        nx, ny, nz = counts
        grid = field.reshape(nz+1, ny+1, nx+1)
        return np.mean([grid[k:k+nz, j:j+ny, i:i+nx].mean()
                        for i, j, k in np.ndindex(2, 2, 2)])
    cells = np.asarray(mesh(list(counts), SIZE, "bench")["tetrahedra"])
    if reverse:
        cells = reverse_layers(counts)[cells]
    return field[cells].mean()


def study(plane=2, layers=2, depth=2, path_m=(.018,.00271,.00041,.020,.00271,.00041)):
    if (any(type(i) is not int or i < 1 for i in (plane, layers))
            or type(depth) is not int or not 0 <= depth <= 5):
        raise ValueError("expected positive mesh counts and depth 0..5")
    counts = (10*plane, 2*plane, layers)
    xyz = _tetra(counts, 3)[0]
    x, y, z = (xyz/SIZE).T
    field = .1*z-.05*x*y*(1-z)
    settings = dict(plane=plane, layers=layers, gap_nm=GAP)
    rows = []
    for trilinear in (False, True):
        for reverse in (False, True):
            motion = dict(trilinear=trilinear)
            row = dict(interpolation="Q1" if trilinear else "P1", reverse_z=reverse)
            row["mean_delta_K"] = volume_mean(counts, field, trilinear, reverse)
            rows.append(row)
            try:
                row["tilt_nrad"] = _mechanical("P1", field, settings, depth, trace=motion,
                                               reverse_z=reverse, trilinear=trilinear)
                row["path"] = (_reflected_path(path_m, counts, field, motion) if reverse
                               else stress_path(path_m, "P1", counts, field, motion))
            except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as exc:
                row["unresolved"] = str(exc)
    return dict(mechanical=counts, depth=depth, gap_nm=GAP, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("plane", "layers", "depth"):
        parser.add_argument("--"+key, type=int, default=argparse.SUPPRESS)
    parser.add_argument("--path-m", type=float, nargs=6, default=argparse.SUPPRESS)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))

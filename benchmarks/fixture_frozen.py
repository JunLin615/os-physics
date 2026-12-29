"""Replay brick temperatures at tetrahedral vertices on the synthetic fixture."""
import argparse
import json

import numpy as np

from os_physics import solid
from .finite_fixture import case
from .fixture_gradient import brick


def at_vertices(delta_K, nodes_m, plane, layers):
    """Sample the registered Q2 lattice at coincident P1 temperature nodes."""
    shape = np.array([20*plane, 4*plane, 2*layers])
    xyz = np.asarray(nodes_m)*shape/[.020, .008, .004]
    index = np.rint(xyz).astype(int)
    if (np.any(index < 0) or np.any(index > shape) or np.any(index%2)
            or not np.allclose(xyz, index, rtol=0., atol=1e-9)):
        raise ValueError("expected coincident corner nodes")
    return np.asarray(delta_K).reshape(shape+1)[tuple(index.T)]


def study(plane=2, layers=2, depth=3):
    """Compare two mechanical discretizations without feeding back the P2 pressure."""
    if any(type(k) is not int or k < 1 for k in (plane, layers)):
        raise ValueError("positive integer mesh counts required")
    if type(depth) is not int or not 0 <= depth <= 5:
        raise ValueError("invalid subdivision depth")
    settings = dict(plane=plane, layers=layers, gap_nm=17.21)
    model = case(**settings)
    body = model["structure"]
    body["stops"][-1]["subdivisions"] = depth
    if body["materials"][0].pop("curve_reference_K") != 300.:
        raise ValueError("material and projected field must share a 300 K datum")
    body["materials"][0]["stiffness_law"]["slope_per_K"] = -.002
    nodes = body["nodes_m"]
    left, right = model["metadata"]["probes"]
    for slope in (0., .4):
        row = dict(**settings, depth=depth, slope_W_m2K_Pa=slope)
        try:
            source = brick(-.002, **settings, start_nm=0., slope=slope,
                           bath_K=299.02, curve_order=12, _temperature=True)
            sample = at_vertices(source.pop("delta_K"), nodes, plane, layers)
            angle = source["tilt_rad"]*1e9
            row.update(brick_nrad=angle, brick_N=source["compression_N"],
                       total_W=source["total_W"])
            if not slope:
                flux = (300.1-299.02)/(.004/100+1/2500)
                analytic = .1-(.004-np.asarray(nodes)[:, 2])*flux/100
                row["affine_error_K"] = float(np.max(np.abs(sample-analytic)))
            fields = solid.solve(**body, delta_K=sample.tolist())
            u = fields["displacement_m"]
            frozen = (u[left][2]-u[right][2])/.008*1e9
            reaction = fields["stop_resultants"][-1]["force_N"][2]
            row.update(frozen_nrad=frozen, frozen_N=reaction,
                       frozen_minus_brick_nrad=frozen-angle)
        except (ArithmeticError, ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plane", type=int, default=2)
    parser.add_argument("--layers", type=int, default=2)
    parser.add_argument("--depth", type=int, default=3)
    for trial in study(**vars(parser.parse_args())):
        print(json.dumps(trial, allow_nan=False), flush=True)

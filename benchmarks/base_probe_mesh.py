"""Keep calibrated drive and physical probe fixed when varying tetrahedral mesh and mode count."""
import argparse
import json

import numpy as np

from os_physics.mesh import solve as mesh
from os_physics.project import run
from .base_probes import request


def case(cells, mirror):
    grid = mesh(cells, [.2, .1, .1], "bench", mirror_axes=mirror)
    data = request()
    data.update(mass_per_s=20., stiffness_s=.0001)
    data["structure"].update(nodes_m=grid["nodes_m"], tetrahedra=grid["tetrahedra"],
                             fixed=[3*i+d for i in grid["node_sets"]["x-"] for d in range(3)],
                             material_ids=[0]*len(grid["tetrahedra"]))
    probe = data["relative_probes"]["side"]
    del probe["log"]
    probe.update(point_m=[.2, .08, .06], truncation_bound=True,
                 readout=dict(tau_s=.005, initial_m=0.))
    return data


def study(base=1, fine=2, count=8):
    if not 0 < base < fine or fine % 2:
        raise ValueError("increase mesh counts to an even fine count for mirror checks")
    for name, cells, mirror in (
            ("base", [2*base, base, base], ""), ("x", [2*fine, base, base], ""),
            ("y", [2*base, fine, base], ""), ("z", [2*base, base, fine], ""),
            ("all", [2*fine, fine, fine], ""), ("mirror", [2*fine, fine, fine], "yz")):
        data = case(cells, mirror)
        result = run(data, "base_history")
        full = result["relative_probes"]["side"]
        row = dict(axis=name, cells=cells, mirror_axes=mirror, full_count=result["count"],
                   point_m=full["point_m"], windows_s=full["windows_s"], coverage=full["coverage"],
                   candidates=full["candidates"], requested_count=count)
        try:
            reduced = run(dict(data, count=count), "base_history")["relative_probes"]["side"]
        except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
            row["truncation_error"] = str(exc)
            yield row
            continue
        for point, other in zip(full["candidates"], reduced["candidates"], strict=True):
            if point["vertices"] != other["vertices"]:
                raise ArithmeticError("probe projection changed on the same mesh")
            delta = np.subtract(other["predicted_m"], point["predicted_m"])
            point["reduced"] = dict(predicted_m=other["predicted_m"],
                                    reduced_minus_full_m=delta.tolist(), **other["truncation"])
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=int, default=1)
    parser.add_argument("--fine", type=int, default=2)
    parser.add_argument("--count", type=int, default=8)
    for row in study(**vars(parser.parse_args())):
        print(json.dumps(row, allow_nan=False), flush=True)

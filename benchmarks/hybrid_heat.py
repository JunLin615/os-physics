"""Offline synthetic voxel absorption plus a separately powered surface film."""
import argparse
import json
from pathlib import Path

import numpy as np
from os_physics import solve

if __package__:
    from .voxel_depth import case
else:
    from voxel_depth import case


def hybrid(n, film_W):
    saved = json.loads((Path(__file__).resolve().parents[1]/"examples/voxel.json").read_text())
    model, faces = case(saved["calculation"], n)
    film = dict(frame="bench", source="independent synthetic surface heater",
                cell_edges_m=[[0,2e-8,0],[2e-8,0,0]], points_m=[[0,0,3e-8]],
                power_W=[film_W], total_W=film_W)
    model.update(metadata=saved["metadata"], tolerance_m=1e-16,
                 additional_sources=dict(film=dict(absorption=film, triangles=faces)))
    return model, faces


def compare(n, film_W):
    model, faces = hybrid(n, film_W)
    result = solve(model)
    a,b = model["absorption"]["calculation"]["result"]["volume"]["power_W"]
    rise = (a*1e-8+b*3e-8+film_W*4e-8)/4e-16
    top = np.array(result["temperature_K"])[faces]-300
    volume = result["projection"]
    film = result["additional_projections"]["film"]
    return dict(n=n, analytic_K=rise, mean_error_K=float(top.mean()-rise),
                peak_error_K=float(abs(top-rise).max()), volume_coverage=volume["coverage"],
                film_unmapped_W=film["unmapped_W"], balance_W=result["balance_W"],
                power_error_W=sum(result["applied_power_W"])-(a+b+film_W),
                volume_moment_error_W_m=volume["moment_error_W_m"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    parser.add_argument("--n", type=int, default=1)
    parser.add_argument("--film-W", type=float, default=1e-12)
    args = parser.parse_args()
    print(json.dumps(hybrid(args.n,args.film_W)[0] if args.emit else compare(args.n,args.film_W)))

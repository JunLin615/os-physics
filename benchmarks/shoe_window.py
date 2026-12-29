"""Fixed rectangular area on a synthetic P1 fixture during bath reversal."""
import json

import numpy as np

from os_physics import solve
from .shoe_restart import coupon, reference


def request(shape=(2, 2, 1), steps=4, window=(.25, .75), gap_um=5.04):
    model, node = coupon(*shape, gap_m=gap_um*1e-6)
    mesh = model["structure"]
    times = np.linspace(0, 1, 2*steps+1)
    ref = reference(mesh, gap_m=gap_um*1e-6, condensed=True, watch=node,
                    baths=[(.5, 290.), (1., 320.)], sample_s=times)
    ids = ref["nodes"]
    triangles = np.searchsorted(ids, mesh["stops"][0]["faces"])
    patch = [[.02,y,z] for y in (.0048,.005) for z in (.0032,.0042)]
    return dict(kind="overlap", frame="coupon", require_full=False,
                a=dict(nodes_m=np.asarray(mesh["nodes_m"])[ids].tolist(),
                       triangles=triangles.tolist()),
                b=dict(nodes_m=patch, triangles=[[0,1,3],[0,3,2]]),
                area_history=dict(times_s=times.tolist(), window_s=window,
                    signed_pressure_Pa=[r["signed_pressure_Pa"] for r in ref["samples"]]))


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    if parser.parse_args().emit:
        print(json.dumps(request()))
    else:
        for shape in ((2,2,1), (4,2,2), (4,4,2)):
            for n in (1,4,16):
                try:
                    r = solve(request(shape, n))
                    print(shape, n, r["area_history"], r["b"]["uncovered_m2"], flush=True)
                except (ValueError, RuntimeError) as exc:
                    print(shape, n, "unresolved", exc)

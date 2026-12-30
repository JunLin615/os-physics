"""Around exact tangency, integrate a virtual probe of the guide cube."""
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np
import scipy

from os_physics import solve
from os_physics.stop_exact import exposure, project


def check(depth=2, time_depth=4):
    case = json.loads((Path(__file__).parents[1]/"examples/guide_foundation.json").read_text())
    out = solve(case)
    mids = {tuple(sorted(edge)): u for edge,u in
            zip(out["mid_edges"],out["mid_displacement_m"],strict=True)}
    gap = Q(2,10**21)
    duration = Q(1,10)
    speed = 4*gap/duration
    total = {}
    for face in ([1,3,7],[1,7,5]):
        # The exact cube solution has no x displacement. Use the native
        # output and its own edge labels without any matrix reconstruction.
        vectors = [out["displacement_m"][i] for i in face]
        vectors += [mids[tuple(sorted(e))] for e in zip(face,face[1:]+face[:1])]
        ends = project(vectors,(1,0,0),[gap]*6)
        arms = [Q(str(case["nodes_m"][i][2]))-Q(1,200) for i in face]
        row = exposure(Q(1,20000),duration,ends,ends,10**11,arms,
                       velocities_m_s=[[speed]*6,[-speed]*6],
                       depth=depth,time_depth=time_depth)
        for key,pair in row.items():
            total[key] = list(map(sum,zip(total.get(key,(0,0)),pair)))
    return dict(numpy=np.__version__,scipy=scipy.__version__,depth=depth,time_depth=time_depth,
                side={key:list(map(float,pair)) for key,pair in total.items()})


if __name__ == "__main__":
    print(json.dumps(check(),allow_nan=False))

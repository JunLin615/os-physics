"""Audit guide_path active cells and first moments at frozen Ritz coefficients."""
from fractions import Fraction as Q
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
import scipy

from os_physics import solve,stop_guide_path
from os_physics.guide_face import face
from os_physics.guide_integral import integrate


def check():
    case = json.loads((Path(__file__).parents[1]/"examples/stop_guide_path.json").read_text())
    rows = []
    native = stop_guide_path.snapshot
    def record(*args):
        row = native(*args)
        p,_,_,_,n,s,_,_,_,end,_,m,_ = args
        means,loads,var = face(m.width,m.stiffness,n,end.reshape(p+1,p+1),
                               nx=m.nx,ny=m.ny,free_m=m.peak,skew_m=s,
                               axial_shift_m=[Q(m.length)*Q(m.width)*Q(g) for g in (m.gy,m.gz)])
        rows.append((row[:4],(means,loads,row[2],var)))
        return row
    with patch.object(stop_guide_path,"snapshot",record):
        solve(case)
    a,b = [integrate(case["width_m"],case["stiffness_N_m3"],case["times_s"],
                     case["panels"],items,time_curvature=case["time_curvature"])
           for items in zip(*rows)]
    errors = [max(abs(Q(r[1][k])-s[1][k]) for r,s in rows) for k in range(3)]
    changes = sum(int(np.count_nonzero((r[0]>0)!=(np.array(s[0])>0))) for r,s in rows)
    info = dict(numpy=np.__version__,scipy=scipy.__version__,changed_active=changes,
                crossings=[obj["sign_crossings"] for obj in (a,b)],
                max_knot_errors=list(map(float,errors)))
    for key in ("impulse_N_s","centered_moment_N_m_s","offset_m"):
        pair = np.asarray(a[key])-np.asarray(b[key])[...,::-1]
        info[key] = pair.astype(float).tolist()
    return info


if __name__ == "__main__":
    print(json.dumps(check(),allow_nan=False))

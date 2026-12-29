"""Local gray-wall checks on a synthetic cubic void, excluding conduction error."""
from itertools import combinations_with_replacement
import json
import sys

import numpy as np
from os_physics import solve
from os_physics.thermal import SIGMA
if __package__:
    from .cavity import case
else:
    from cavity import case


def model(method="contour", power=9):
    c = case(power)
    s = c["structure"]
    s["nodes_m"] = s["nodes_m"][:64]
    s["tetrahedra"] = [cell for cell in s["tetrahedra"] if max(cell)<64]
    s["material_ids"] = [0]*len(s["tetrahedra"])
    s["fixed"] = [0,1,2,4,5,14]
    wall = c["cavities"][0]
    wall.update(faces=wall["faces"][:12], source="synthetic graded walls",
                emissivity=np.linspace(.15,.9,12).tolist(), method=method)
    c.update(absorption=None, triangles=[], observe=[0,1,4,5],
             fixed_K={str(i):275+180*x+80*y-120*z
                      for i,(x,y,z) in enumerate(s["nodes_m"])})
    return c


def reference(c, geometry):
    # Integrate multinomial terms on a triangle. Each degree-four
    # monomial has mean weight 1/15, multiplied by (1+n_i)/7 for N_i.
    spec = c["cavities"][0]
    faces = np.asarray(spec["faces"])
    eps = np.asarray(spec["emissivity"])
    t = np.array([c["fixed_K"][str(i)] for i in range(64)])[faces]
    emitted = np.zeros_like(t)
    for ids in combinations_with_replacement(range(3),4):
        emitted += np.prod(t[:,ids],axis=1)[:,None]*(1+np.bincount(ids,minlength=3))/105
    emitted *= (eps*SIGMA*.005)[:,None]
    # Propagate watts from the emitting face, reflecting each unabsorbed remainder.
    f = np.asarray(geometry["view_factors"])
    bounce = emitted.sum(axis=1)
    absorbed = np.zeros(len(eps))
    for _ in range(500):
        arriving = bounce @ f
        absorbed += arriving*eps
        bounce = arriving*(1-eps)
        if bounce.sum() < 1e-13:
            break
    else:
        raise ArithmeticError("unresolved reflections")
    load = np.zeros(64)
    np.add.at(load,faces,emitted-absorbed[:,None]/3)
    return emitted.sum(axis=1), absorbed, load[np.unique(faces)]


if __name__ == "__main__":
    c = model()
    if "--emit" in sys.argv:
        print(json.dumps(c))
        sys.exit()
    result = solve(c)["cavities"][0]
    emission, absorption, local = reference(c,result["geometry"])
    for rays in (6,9,12,15,None):
        r = solve(model("rays",rays))["cavities"][0] if rays else result
        print(json.dumps(dict(rays=2**rays if rays else 0, balance_W=r["balance_W"],
              max_face_error_W=max(abs(r["outward_W"]-(emission-absorption))),
              max_node_error_W=max(abs(r["nodal_outward_W"]-local)))))
    for n in (1,2,3):
        refined = model()
        refined["cavities"][0]["subdivisions"] = n
        r = solve(refined)["cavities"][0]
        print(json.dumps(dict(subdivisions=n,face0_W=r["outward_W"][0],
                              first_node_W=r["nodal_outward_W"][0],balance_W=r["balance_W"])))

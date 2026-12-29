"""Read a side gauge from a cube in a prescribed linear thermal gradient."""
import json
import numpy as np
from os_physics import mesh, solid
from os_physics.patch_motion import solid_surface


def case(n=2, order=2):
    grid = mesh.solve([n]*3, [.01]*3, "bench")
    nodes = np.asarray(grid["nodes_m"])
    sets = grid["node_sets"]
    fixed = [3*i for i in sets["x-"]]+[3*i+1 for i in sets["y-"]]+[2]
    states = [solid.solve(frame="bench", nodes_m=grid["nodes_m"], tetrahedra=grid["tetrahedra"],
                          materials=[dict(E_Pa=70e9, nu=.25, alpha_per_K=2e-5)],
                          material_ids=[0]*len(grid["tetrahedra"]), fixed=fixed, order=order,
                          delta_K=(g*nodes[:, 2]).tolist()) for g in (0., 1000.)]
    data = solid_surface(frame="bench", nodes_m=grid["nodes_m"], triangles=grid["faces"]["x+"],
                         snapshots=states)
    patch = dict(nodes_m=[[.01,y,z] for y,z in [(.002,.003),(.002,.009),(.008,.009),(.008,.003)]],
                 triangles=[[0,1,2],[0,2,3]], gains=[0,1,1,0])
    return dict(data, times_s=[0,1], window_s=[0,1], patch=patch, axis=[0,1,0])


if __name__ == "__main__":
    print(json.dumps(case(), allow_nan=False))

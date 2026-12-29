"""Emit a replayable synthetic gradient with matched side and top readings."""
import json

from os_physics import mesh


def case(n=1):
    grid = mesh.solve([n]*3, [.01]*3, "bench")
    sets = grid["node_sets"]
    fixed = [3*i for i in sets["x-"]]+[3*i+1 for i in sets["y-"]]+[2]
    structure = dict(frame="bench", nodes_m=grid["nodes_m"], tetrahedra=grid["tetrahedra"],
                     materials=[dict(E_Pa=70e9, nu=.25, alpha_per_K=2e-5)],
                     material_ids=[0]*len(grid["tetrahedra"]), fixed=fixed, order=2)
    states = [dict(delta_K=[g*z for _,_,z in grid["nodes_m"]]) for g in (0., 1000.)]
    square = [(.002,.002), (.002,.008), (.008,.008), (.008,.002)]
    gauges = {}
    for name, face, nodes in (("side", "x+", [[.01,y,z] for y,z in square]),
                              ("top", "z+", [[x,y,.01] for x,y in square])):
        patch = dict(nodes_m=nodes, triangles=[[0,1,2],[0,2,3]])
        gauges[name] = dict(patch=patch, triangles=grid["faces"][face],
                            axis=[0,1,0], window_s=[0,1], pose=True)
    return dict(structure=structure, times_s=[0,1], states=states, gauges=gauges)


if __name__ == "__main__":
    print(json.dumps(case(), allow_nan=False))

"""Two bonded cubes with a finite thermal contact conductance."""
import json
from benchmarks.mesh_pulse import pulse


def joint():
    j = pulse()
    h = j["history"]
    h["layers"].pop()
    row = h["layers"][0]
    layer = row["layer"]
    mesh = layer["mesh"]
    for point in mesh["nodes_m"]:
        point[0] /= 2
    mesh["nodes_m"].extend([[.02, y, z] for x,y,z in mesh["nodes_m"] if x])
    right = [1,8,3,9,5,10,7,11]
    mesh["tetrahedra"].extend([[right[i] for i in cell] for cell in mesh["tetrahedra"]])
    mesh["faces"]["right"] = [[right[i] for i in face] for face in mesh["faces"]["right"]]
    mesh["cell_regions"][6:] = ["cap"]*6
    layer["regions"]["cap"] = "tip"
    row.update(expected_regions={b:dict(centroid_m=[x,.005,.005], volume_m3=1e-6)
                                 for b,x in [("body",.005),("tip",.015)]},
               retained_m3=dict(body=1e-6, tip=1e-6))
    h["assignments"]["tip"] = "alloy"
    h.update(initial_K=dict(body=310,tip=300), power_W={}, baths={},
             interfaces=[dict(sides=[["body","alloy"],["tip","alloy"]],W_m2K=1000)])
    j["segments"] = [dict(dt_s=1e-6), dict(dt_s=1e-6, base_m_s2=[0,1,0],power_W=dict(tip=2))]
    return j


if __name__ == "__main__":
    print(json.dumps(joint(), indent=2))

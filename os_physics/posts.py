"""Separate bonded instrument seats and posts on an independently cooled bench."""
from copy import deepcopy

from . import bench


def example(offset_m=0., stiffness_N_m3=5e11, conductance_W_m2K=1500,
            capacity_J_K=.4, shortening_m=5.5e-6):
    if not abs(offset_m) < .01:
        raise ValueError("keep partial overlap with each seat")
    job = bench.example(False, 2000)
    a = job["assembly"]
    a["ties"][0]["capacity_J_K"] = capacity_J_K
    for stage in a["stages"]:
        stage["shortening_m"] = [shortening_m]
    a["joints"] = []
    for bath in a["baths"]:
        pad = bath["face"][0]
        name = pad+"_post"
        bath["face"][0] = name
        post = deepcopy(a["bodies"][pad])
        del a["bodies"][pad]["foundations"]
        mesh = post["mesh"]
        # Stretch the example cube vertically and give the upper face a seat tag.
        head, rows = mesh["text"].split("$Nodes\n8\n")
        points, tail = rows.split("$EndNodes")
        points = [line.rsplit(" ", 1)[0]+" "+str(2*int(line.split()[-1]))
                  for line in points.splitlines()]
        mesh["text"] = (head.replace('4\n2 1 "mount"', '5\n2 5 "seat"\n2 1 "mount"')
                        +"$Nodes\n8\n"+"\n".join(points)+"\n$EndNodes"
                        +tail.replace("$Elements\n12", "$Elements\n14")
                        .replace("$EndElements", "13 2 2 5 5 5 6 8\n14 2 2 5 5 5 8 7\n$EndElements"))
        mesh["placement"] = dict(local_frame=name, axes=[[1,0,0],[0,1,0],[0,0,1]],
                                 origin_m=[0 if pad == "hot" else .01, offset_m, -.02])
        a["bodies"][name] = post
        a["thermal"]["initial_K"][name] = 300
        a["joints"].append(dict(a=[pad, "foot"], b=[name, "seat"],
                                overlap_m2=.01*(.01-abs(offset_m)),
                                stiffness_N_m3=stiffness_N_m3, conductance_W_m2K=conductance_W_m2K))
    return job


def compare(groups):
    """Each row is a simultaneous setting of assembly tolerances."""
    rows = {}
    for name, settings in groups.items():
        result = bench.solve(**example(**settings))
        rows[name] = dict(settings=settings, phases=result["phases"], end_s=result["end_s"],
                          targets=result["targets"])
    return rows

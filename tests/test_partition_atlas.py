from copy import deepcopy
import unittest

import numpy as np

from os_physics import partition_contact, project, _partition_skin
from test_partition_contact import case


def two_sides():
    j = case()
    mesh = j["reference"]
    mesh["nodes_m"] += [[y,x,3-z] for x,y,z in mesh["nodes_m"]]
    mesh["tetrahedra"] += [[n+9 for n in row] for row in mesh["tetrahedra"]]
    for key in ("cell_regions","cell_bodies"):
        mesh[key] *= 2
    for triangles in mesh["faces"].values():
        triangles += [[n+9 for n in triangles[0]]]
    for group in j["fields"].values():
        for fields in group.values():
            fields["nodes"] += [n+9 for n in fields["nodes"]]
            fields["temperature_K"] *= 2
            fields["displacement_m"] *= 2
    step = j["edits"][1]
    step.pop("rebuilt")
    step["retreat"] = ["bar"]
    a = step["advance"]
    a["fixed"] = list(range(54))
    f = a["follower"]
    f["pairs"][0]["friction"]["wear_m3_J"] = .001
    f.update(carry=True,identities={"bar":["lower","upper"]})
    # Move the upper seat separately to compress both gaps by 1 mm.
    mesh["cell_bodies"][-1] = "upper_seat"
    mesh["faces"]["cap"] = [mesh["faces"]["base"].pop()]
    fields = j["fields"]["seat"]["C"]
    j["fields"]["upper_seat"] = dict(C={k:v[4:] for k,v in fields.items()})
    j["fields"]["seat"]["C"] = {k:v[:4] for k,v in fields.items()}
    for edit in j["edits"]:
        edit["fill"]["upper_seat"] = edit["fill"]["seat"]
    f["skins"]["upper_seat"] = "cap"
    f["pairs"].append(dict(f["pairs"][0],target="upper_seat"))
    for pose in f["translations_m"]:
        pose["upper_seat"] = [0,0,-.022]
    f["expected"] = partition_contact.registration(mesh,fixed=a["fixed"],skins=f["skins"],
                                                   identities=f["identities"])
    return j


def resume(j,mesh):
    step = deepcopy(j["edits"][1])
    step["time_s"] = 2.
    a = step["advance"]
    a["fixed"] = list(range(3*len(mesh["nodes_m"])))
    f = a["follower"]
    f["translations_m"] = [dict(bar=[x,0,-.011],upper_seat=[0,0,-.022]) for x in (.006,.007)]
    tags = ["lower" if mesh["nodes_m"][t[0]][2]<1.5 else "upper"
            for t in mesh["faces"]["top"]]
    f["identities"] = dict(bar=tags)
    f["history_axes"] = dict(bar=dict(lower=[0,0,-1],upper=[0,0,1]))
    f["expected"] = partition_contact.registration(mesh,fixed=a["fixed"],skins=f["skins"],
        identities=f["identities"],history_axes=f["history_axes"])
    j["edits"].append(step)
    return project.run(j,"partition_history")["history"][2]


class Atlas(unittest.TestCase):
    def test_retreat(self):
        j = two_sides()
        first = project.run(j,"partition_history")["history"][1]
        self.assertAlmostEqual(first["interval"]["contact_J"],2*.048,11)
        cut = first["retreat"]
        self.assertAlmostEqual(cut["cuts"]["bar"]["removed_m3"],.096e-3,13)
        row = resume(j,cut["rebuilt"])
        record = row["interval"]["contact_steps"][0]
        transfer = record["skin_transfer"]["bar"]
        chart = transfer["chart"]
        self.assertEqual(chart["before_projected_m2"],[.5,.5])
        for tag,parents in zip(chart["after_identities"],chart["parent_faces"]):
            if parents:
                self.assertEqual(list(parents),["0" if tag=="lower" else "1"])
        for tag in ("lower","upper"):
            self.assertGreater(transfer["identities"][tag]["carried_m2"],.49)
        self.assertAlmostEqual(transfer["wear"]["before"]["slip_J"],.096,11)
        self.assertAlmostEqual(sum(transfer["heat"]["retained"].values()),
                               transfer["wear"]["retained"]["slip_J"],12)
        self.assertGreater(transfer["spring_after_J"],0.)
        self.assertAlmostEqual(row["interval"]["imbalance_J"],0.,9)

    def test_ambiguity(self):
        x = np.array([[0,0,0],[1,0,0],[0,1,0]])
        data = dict(patches=dict(bar=dict(reference_m=[x,x+[0,0,1]],material=["A","A"])))
        skin = _partition_skin._skins(data,"reference_m")["bar"]
        with self.assertRaisesRegex(ValueError,"ambiguous"):
            _partition_skin._chart(skin,[0,0,1],x[0])
        with self.assertRaisesRegex(ValueError,"missing"):
            _partition_skin._atlas(skin,{"a":[0,0,1]},["a","b"],{})

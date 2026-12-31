"""Synthetic insulated bar shortened after heating and then extended."""
import json

from os_physics import examples


def job():
    case = examples.load("mesh_project")
    layers = []
    for i, (key, scale) in enumerate([("base", 1.), ("fine", .5), ("base", 1.)]):
        layer = examples.load("mesh_project")["layers"][key]
        for point in layer["mesh"]["nodes_m"]:
            point[0] *= scale
        spec = dict(centroid_m=[.01*scale, .005, .005], volume_m3=2e-6*scale)
        layers.append(dict(time_s=i, layer=layer, expected_regions=dict(body=spec),
                           retained_m3=dict(body=1e-6 if i else 2e-6)))
    return dict(source=case["source"], frame=case["frame"], layers=layers,
                assignments=case["assignments"], materials=case["materials"],
                capacity_J_m3K=dict(alloy=1e6), conductivity_W_mK=dict(alloy=10),
                reference_K=300, fixed_axes=case["fixed_axes"], power_W=dict(body=1))


if __name__ == "__main__":
    print(json.dumps(job()))

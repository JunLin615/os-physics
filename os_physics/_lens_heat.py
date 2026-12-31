"""Resolve lens patches on every mesh, then use the assembly heat balance."""
import numpy as np

from . import assembly


def evaluate(case, patches, *, sources, baths, **options):
    x = np.asarray(case["nodes_m"])
    surfaces = {}
    for name, side in patches.items():
        surfaces[name+"_clear"] = side["clear"]
        surfaces[name+"_band"] = side["pads"].reshape(-1, 3)
        surfaces[name] = np.vstack((side["clear"], surfaces[name+"_band"]))
        for i, faces in enumerate(side["pads"]):
            surfaces[f"{name}_{i}"] = faces

    def patch(name):
        if name not in surfaces:
            raise ValueError(f"unknown lens thermal patch {name}")
        return surfaces[name]

    loads = {}
    for name, spec in sources.items():
        if (set(spec)-{"power_scale"} != {"patch", "power_W", "source"}
                or not 0 <= spec["power_W"] < np.inf):
            raise ValueError("lens heating needs patch, nonnegative power_W and source")
        faces = patch(spec["patch"])
        a, b, c = x[faces].transpose(1, 0, 2)
        area = np.linalg.norm(np.cross(b-a, c-a), axis=1).sum()/2
        loads[name] = dict(surface_flux=dict(faces=faces.tolist(), source=spec["source"],
                                            inward_W_m2=float(spec["power_W"]/area)))
        if "power_scale" in spec:
            loads[name]["power_scale"] = spec["power_scale"]
    if "initial_K" in options and np.isscalar(options["initial_K"]):
        options["initial_K"] = [options["initial_K"]]*len(x)
    settings = dict(structure=case, absorption=None, triangles=[], fixed_K={},
                    observe=np.unique(surfaces["front_clear"]).tolist(),
                    additional_sources=loads,
                    thermal_baths=[dict(faces=patch(name).tolist(), **spec)
                                   for name, spec in baths.items()], **options)
    fields = assembly.solve(**settings)
    motion = fields.pop("structure")
    fields.update(bath_patches=list(baths), sources=sources, reference_K=settings["reference_K"],
                  peak_K=max(fields["temperature_K"]), minimum_K=min(fields["temperature_K"]))
    return motion, fields

"""Resolve lens patches on every mesh, then use the assembly heat balance."""
import numpy as np

from . import assembly


def _patches(patches):
    surfaces = {}
    for name, side in patches.items():
        surfaces[name+"_clear"] = side["clear"]
        surfaces[name+"_band"] = side["pads"].reshape(-1, 3)
        surfaces[name] = np.vstack((side["clear"], surfaces[name+"_band"]))
        for i, faces in enumerate(side["pads"]):
            surfaces[f"{name}_{i}"] = faces

    return surfaces


def evaluate(case, patches, *, sources, baths, **options):
    x = np.asarray(case["nodes_m"])
    surfaces = _patches(patches)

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


def supported(case, patches, thermal, guide, contact, moves_m, friction_fraction):
    """P1 lens in a separate elastic guide, moving rigid rear seat and bath."""
    from . import solve

    if set(thermal) != {"reference_K", "conductivity_W_mK", "sources", "times_s",
                        "initial_K", "capacity_J_m3K"}:
        raise ValueError("provide transient lens properties and sources, with bath on contact only")
    if not isinstance(moves_m, list) or not moves_m or len(moves_m)+1 != len(thermal["times_s"]):
        raise ValueError("one rigid rear seat translation per thermal interval")
    if (set(guide) != {"normal_N_m3", "tangent_N_m3"} or "other" in contact
            or "faces" in contact or "bath_K" not in contact):
        raise ValueError("give front guide stiffnesses and a rigid rear contact with bath_K")
    x = np.asarray(case["nodes_m"])
    surfaces = _patches(patches)
    heat = dict(thermal)
    sources = heat.pop("sources")
    power = np.zeros(len(x))
    for spec in sources.values():
        if (set(spec) != {"patch", "power_W", "source"} or spec["patch"] not in surfaces
                or not 0 <= spec["power_W"] < np.inf or not isinstance(spec["source"], str)
                or not spec["source"].strip()):
            raise ValueError("give known patch, nonnegative power_W and source")
        ids = surfaces[spec["patch"]]
        a, b, c = x[ids].transpose(1, 0, 2)
        area = np.linalg.norm(np.cross(b-a,c-a),axis=1)/2
        np.add.at(power, ids.ravel(), np.repeat(area*spec["power_W"]/(3*area.sum()), 3))
    if np.isscalar(heat["initial_K"]):
        heat["initial_K"] = [heat["initial_K"]]*len(x)
    heat.update(fixed_K={}, nodal_power_W=power.tolist())
    params = dict(structure=dict(case), thermal=heat,
                  foundations=[dict(faces=surfaces["front_band"].tolist(), **guide)],
                  patches=[dict(faces=surfaces["back_band"].tolist(), **contact)],
                  steps=[dict(support_m=[move]) for move in moves_m],
                  friction_heat_to_faces=[friction_fraction])
    resolved = dict(kind="surface_contact", **params, metadata=dict(sources=sources))
    return resolved, solve(resolved)

"""Parametric laminated spreader or right-angle bracket, in SI."""
import numpy as np

from . import parts


def build(frame, source, size_m, shape, layers, materials, ports, leg=None,
          tolerance_m=1e-10, **settings):
    """Build an editable parts case. Origin is the bottom of the horizontal stack."""
    length, width = size_m
    nx, ny = shape
    blocks, bonds, anchors = {}, [], {}

    def block(name, origin, size, counts, material):
        if name in blocks or not isinstance(name, str) or not name:
            raise ValueError("give distinct layer names, reserving leg and heel for brackets")
        blocks[name] = dict(origin_m=origin, size_m=size, shape=counts, material=material)

    if not layers:
        raise ValueError("provide at least one horizontal layer")
    z = 0.
    previous = None
    for layer in layers:
        if set(layer) != {"name", "thickness_m", "count", "material"}:
            raise ValueError("layers require name, thickness_m, count and material")
        name, height = layer["name"], layer["thickness_m"]
        block(name, [0., 0., z], [length, width, height], [nx, ny, layer["count"]], layer["material"])
        if previous is not None:
            bonds.append([previous, "z+", name, "z-"])
        z += height
        previous = name
    if leg is not None:
        if len(layers) != 1 or set(leg) != {"size_m", "shape", "material"}:
            raise ValueError("leg requires one arm layer and leg size_m, shape and material")
        depth, drop = leg["size_m"]
        nd, nz = leg["shape"]
        block("heel", [-depth, 0., 0.], [depth, width, z],
              [nd, ny, layers[0]["count"]], leg["material"])
        block("leg", [-depth, 0., -drop], [depth, width, drop],
              [nd, ny, nz], leg["material"])
        bonds.extend([["heel", "x+", previous, "x-"], ["heel", "z-", "leg", "z+"]])

    for label, spec in ports.items():
        entry = spec.copy()
        part, side = entry["part"], entry["face"]
        if part not in blocks or side not in ("x+", "x-", "y+", "y-", "z+", "z-"):
            raise ValueError(f"unknown part or face for {label}")
        if "fractions" in entry:
            rect = np.asarray(entry.pop("fractions"), float)
            if ("window_m" in entry or rect.shape != (2, 2) or not np.isfinite(rect).all()
                    or rect.min() < 0 or rect.max() > 1 or np.any(rect[0] >= rect[1])):
                raise ValueError(f"provide ordered face fractions for {label}")
            axis = "xyz".index(side[0])
            uvw = np.insert(rect, axis, float(side[1] == "+"), axis=1)
            b = blocks[part]
            entry["window_m"] = (b["origin_m"]+uvw*b["size_m"]).tolist()
        anchors[label] = entry
    return dict(kind="parts", source=source, frame=frame, materials=materials, parts=blocks,
                bonds=bonds, anchors=anchors, tolerance_m=tolerance_m, **settings)


def solve(frame, source, size_m, shape, layers, materials, ports, leg=None,
          tolerance_m=1e-10, order=1, gravity_m_s2=(0, 0, 0), thermal=None, mirrors=None):
    """Resolve all geometry first, then run the standard named solid or thermal solve."""
    from . import solve as run
    model = build(frame, source, size_m, shape, layers, materials, ports, leg,
                  tolerance_m, order=order, gravity_m_s2=gravity_m_s2, thermal=thermal, mirrors=mirrors)
    result = run(model)
    fields = result["fields"]
    motion = fields if thermal is None else fields["structure"]
    xx, yy, zz, xy, yz, zx = np.asarray(motion["stress_Pa"]).T
    mises = np.sqrt(((xx-yy)**2+(yy-zz)**2+(zz-xx)**2)/2+3*(xy**2+yz**2+zx**2))
    owners = np.asarray(result["cell_parts"])
    summary = dict(cells=len(owners), peak_cell_mises_Pa={
        name: float(mises[owners == name].max()) for name in model["parts"]})
    if thermal is not None:
        summary.update(peak_final_K=max(fields["temperature_K"]))
        if "history_K" in fields:
            summary["sampled_max_K"] = list(map(max, fields["history_K"]))
            summary["net_J"] = {key: sum(row[key] for row in fields["intervals"])
                                for key in ("input_J", "sink_J", "stored_J", "imbalance_J")}
    return dict(model=model, summary=summary, result=result)

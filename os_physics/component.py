"""Parametric laminated spreader or right-angle bracket, in SI."""
import numpy as np

from . import parts


def build(frame, source, size_m, shape, layers, materials, ports, leg=None,
          tolerance_m=1e-10, holes=None, **settings):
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
        if holes is not None:
            blocks[name]["holes"] = holes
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
            if "hole_index" in entry:
                hole = entry["hole_index"]
                if (type(hole) is not int or not 0 <= hole < len(b.get("holes", []))
                        or axis == 2):
                    raise ValueError("use a valid hole_index with an x or y face")
                lo, hi = np.asarray(b["holes"][hole], float)
                uvw[:, :2] = lo+uvw[:, :2]*(hi-lo)
                uvw[:, axis] = (lo if side[1] == "+" else hi)[axis]
            entry["window_m"] = (b["origin_m"]+uvw*b["size_m"]).tolist()
        anchors[label] = entry
    return dict(kind="parts", source=source, frame=frame, materials=materials, parts=blocks,
                bonds=bonds, anchors=anchors, tolerance_m=tolerance_m, **settings)


def solve(frame, source, size_m, shape, layers, materials, ports, leg=None,
          tolerance_m=1e-10, order=1, gravity_m_s2=(0, 0, 0), thermal=None, mirrors=None,
          settling=None, holes=None):
    """Resolve all geometry first, then run the standard named solid or thermal solve."""
    from . import solve as run
    model = build(frame, source, size_m, shape, layers, materials, ports, leg,
                  tolerance_m, holes=holes, order=order, gravity_m_s2=gravity_m_s2, thermal=thermal, mirrors=mirrors)
    if settling is not None:
        if not isinstance(settling, dict) or not thermal or "times_s" not in thermal:
            raise ValueError("settling requires settings and a transient thermal solve")
        if settling.get("limit_m") is not None:
            model["thermal"] = dict(thermal, snapshot_indices=list(range(len(thermal["times_s"]))))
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
    output = dict(model=model, summary=summary, result=result)
    if settling is not None:
        _settling(output, **settling)
    return output


def _settling(output, *, start_s, dwell_s, port=None, limit_K=None, limit_m=None,
              steady_thermal=None):
    """Earliest in-band sample maintained through the end, relative to initial or steady fields."""
    from . import solve as run

    result = output["result"]
    fields = result["fields"]
    t = np.asarray(fields["times_s"])
    if (any(type(x) not in (int, float) or not np.isfinite(x)
            for x in (start_s, dwell_s)) or not t[0] <= start_s <= t[-1] or dwell_s < 0):
        raise ValueError("use start_s within the history and nonnegative dwell_s")
    if limit_K is None and limit_m is None:
        raise ValueError("give limit_K or limit_m")
    if any(type(x) not in (float, int) or not np.isfinite(x) or x < 0
           for x in (limit_K, limit_m) if x is not None):
        raise ValueError("give nonnegative settling limits")
    nodes = slice(None)
    if port is not None:
        if port not in result["anchors"]:
            raise ValueError(f"unknown settling port {port}")
        nodes = result["anchors"][port]["nodes"]
    reference = None
    if steady_thermal is not None:
        if not isinstance(steady_thermal, dict) or "times_s" in steady_thermal:
            raise ValueError("provide a steady thermal case as steady_thermal")
        output["steady"] = run(dict(output["model"], thermal=steady_thermal, mirrors=None))
        reference = output["steady"]["fields"]
    report = dict(port=port, start_s=start_s, dwell_s=dwell_s, end_s=float(t[-1]),
                  reference="steady" if reference else "initial")
    good = np.ones(len(t), bool)
    if limit_K is not None:
        temperature = np.asarray(fields["history_K"])
        target = reference["temperature_K"] if reference else temperature[0]
        error = np.max(abs((temperature-target)[:, nodes]), axis=1)
        report.update(limit_K=limit_K, max_error_K=error.tolist())
        good &= error <= limit_K
    if limit_m is not None:
        u = np.asarray([row["structure"]["displacement_m"] for row in fields["snapshots"]])
        target = reference["structure"]["displacement_m"] if reference else u[0]
        error = np.linalg.norm((u-target)[:, nodes], axis=2).max(axis=1)
        report.update(limit_m=limit_m, max_error_m=error.tolist())
        good &= error <= limit_m
    eligible = np.flatnonzero((t >= start_s) & np.logical_and.accumulate(good[::-1])[::-1])
    entry = float(t[eligible[0]]) if len(eligible) else None
    status = ("outside" if entry is None else
              "short_dwell" if t[-1]-entry < dwell_s else "settled")
    report.update(status=status, entry_s=entry,
                  elapsed_s=entry-start_s if status == "settled" else None)
    output["summary"]["settling"] = report

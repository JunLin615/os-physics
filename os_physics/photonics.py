"""Import a beam calculation from OS Photonics without runtime dependencies."""
import math

import numpy as np


def _audit_rays(rays, bands, points, watts, tolerance_W, tolerance_m):
    """Cross-check input rays against ordered heat samples and band sums."""
    if rays is None:
        return dict(scope="aggregate")
    if not rays or len(rays) != len(watts):
        raise ValueError("provide one heat sample per incident ray")
    x = np.asarray([r["point_m"] for r in rays], float)
    p = np.asarray([r["power_W"] for r in rays], float)
    if (x.shape != points.shape or p.shape != watts.shape or not np.isfinite(x).all()
            or not np.isfinite(p).all() or np.any(p <= 0)):
        raise ValueError("check incident ray coordinates and positive powers")
    error = float(np.max(np.linalg.norm(x - points, axis=1)))
    if error > tolerance_m or np.any(watts - p > tolerance_W):
        raise ValueError("heat locations or powers inconsistent with incident rays")
    sums = {}
    for ray, incident, absorbed in zip(rays, p, watts):
        # A single-band callback may omit the label on its input ray.
        label = ray.get("band", next(iter(bands)) if len(bands) == 1 else None)
        if label not in bands:
            raise ValueError("incident ray references unknown band")
        pair = sums.setdefault(label, np.zeros(2))
        pair += incident, absorbed
    if sums.keys() != bands.keys():
        raise ValueError("band without incident rays")
    for label, pair in sums.items():
        reported = [bands[label]["incident_W"], bands[label]["absorbed_W"]]
        if np.max(np.abs(pair - reported)) > tolerance_W:
            raise ValueError(f"check incident and absorbed watts for band {label}")
    return dict(scope="rays", count=len(rays), max_position_error_m=error)


def _samples(rays, samples, bands, watts, tolerance):
    """Check detailed film outputs against each point and both exit channels."""
    if not isinstance(samples, list) or rays is None or len(samples) != len(rays):
        raise ValueError("expected one film sample per incident ray")
    exits = {name: ([], []) for name in bands}
    errors = []
    for i, (ray, row, absorbed) in enumerate(zip(rays, samples, watts, strict=True)):
        if not isinstance(row, dict) or any(
                type(row.get(k)) not in (int, float) or not math.isfinite(row[k])
                for k in ("R", "T", "A")):
            raise ValueError(f"expected finite film fractions at sample {i}")
        p = ray["power_W"]
        r, t, a = (p*row[k] for k in ("R", "T", "A"))
        # Beam heat clips tiny negative absorption to zero. Retain the
        # signed fraction in balance and check the clipping error in watts.
        err = max(-r, -t, abs(a-absorbed), abs(p-r-t-a))
        if not math.isfinite(err) or err > tolerance:
            raise ValueError(f"film power mismatch at sample {i}")
        errors.append(float(err))
        label = ray.get("band", next(iter(bands)))
        exits[label][0].append(r)
        exits[label][1].append(t)
    for name, (reflected, transmitted) in exits.items():
        if max(abs(math.fsum(values)-bands[name][key]) for values, key in
               ((reflected, "reflected_W"), (transmitted, "transmitted_W"))) > tolerance:
            raise ValueError(f"film exit powers disagree for band {name}")
    return dict(count=len(samples), max_error_W=max(errors))


def with_beam(case, calculation, *, tolerance_W=1e-10, tolerance_m=1e-9):
    """Replace the absorption input after verifying the optical energy ledger."""
    if case["kind"] != "assembly" or calculation["input"]["task"] != "beam":
        raise ValueError("expected an assembly and a Photonics beam calculation")
    heat, metadata = _checked_beam(calculation, tolerance_W, tolerance_m)
    if heat["frame"] != case["structure"]["frame"]:
        raise ValueError("transform optical and thermal coordinates into one frame first")
    return dict(case, absorption=heat, metadata=dict(case.get("metadata", {}), **metadata))


def _checked_beam(calculation, tolerance_W, tolerance_m):
    if calculation["input"]["task"] != "beam":
        raise ValueError("expected a Photonics beam calculation")
    if min(tolerance_W, tolerance_m) < 0 or not np.isfinite([tolerance_W, tolerance_m]).all():
        raise ValueError("use finite nonnegative optical tolerances")
    result = calculation["result"]
    heat = result["heat"]
    if not heat or not result["bands"]:
        raise ValueError("need integrated film absorption, check optical coverage")
    total = 0.
    for name, band in result["bands"].items():
        p,r,t,a = [band[key+"_W"] for key in ("incident","reflected","transmitted","absorbed")]
        if (band["uncovered_W"] != 0 or not np.isfinite([p,r,t,a]).all() or min(p,r,t,a)<0
                or abs(p-r-t-a) > tolerance_W):
            raise ValueError(f"incomplete or unbalanced optical band {name}")
        total += a
    if not np.isfinite([total, heat["total_W"], result["balance_error_W"]]).all() or (
            max(abs(total-heat["total_W"]), abs(result["balance_error_W"])) > tolerance_W):
        raise ValueError("check optical watt balance")
    points = np.asarray(heat["points_m"], float)
    watts = np.asarray(heat["power_W"], float)
    if (watts.ndim != 1 or not watts.size or points.shape != (len(watts),3) or not np.isfinite(points).all()
            or np.any(watts < 0) or not np.isfinite(watts).all()
            or abs(watts.sum()-total)>tolerance_W):
        raise ValueError("check point powers")
    audit = _audit_rays(calculation["input"].get("rays"), result["bands"], points, watts,
                        tolerance_W, tolerance_m)
    if result.get("samples") is not None:
        audit["film_samples"] = _samples(calculation["input"].get("rays"), result["samples"],
                                         result["bands"], watts, tolerance_W)
    if watts.sum() > 0:
        centroid = np.asarray(result["centroid_m"], float)
        if (centroid.shape != (3,) or not np.isfinite(centroid).all()
                or np.linalg.norm(np.average(points,axis=0,weights=watts)-centroid)>tolerance_m):
            raise ValueError("check optical centroid")
    metadata = dict(beam_input=calculation["input"], optical_audit=audit,
                    optical_balance_W=result["balance_error_W"], optical_centroid_m=result["centroid_m"])
    return heat, metadata


def beam_face(*, case, calculation, face, tolerance_W=1e-10, tolerance_m=1e-9):
    """Deposit checked point powers into containing surface cells of a thermal grid."""
    if case.get("kind") != "thermal" or face not in ("x-", "x+", "y-", "y+", "z-", "z+"):
        raise ValueError("choose a Cartesian thermal grid face")
    grid = case["grid"]
    faces = grid.get("faces") or {}
    bc = faces.get(face, {})
    if "absorption" in bc or "temperature_K" in bc or "flux_W_m2" in bc:
        raise ValueError("choose a free or cooled face without existing absorption")
    heat, audit = _checked_beam(calculation, tolerance_W, tolerance_m)
    if heat["frame"] != grid.get("frame", "local"):
        raise ValueError("register the beam in the grid frame first")
    shape = grid["shape"]
    d = np.asarray(grid["spacing_m"], float)
    origin = np.asarray(grid.get("origin_m", [0]*3), float)
    if (len(shape) != 3 or any(type(n) is not int or n < 1 for n in shape)
            or origin.shape != (3,) or d.shape != (3,) or not np.isfinite([d, origin]).all()
            or min(d) <= 0):
        raise ValueError("check grid dimensions, spacing and origin")
    normal = "xyz".index(face[0])
    plane = origin[normal] + (shape[normal]*d[normal] if face[1] == "+" else 0.)
    points = np.asarray(heat["points_m"], float)
    powers = np.asarray(heat["power_W"], float)
    gap = np.abs(points[:, normal]-plane)
    if np.any(gap > tolerance_m):
        raise ValueError("beam points off the selected plane")
    centers = points.copy()
    centers[:, normal] = plane
    axes = "xyz".replace(face[0], "")
    indices = []
    dims = []
    area = 1.
    for name in axes:
        i = "xyz".index(name)
        edges = origin[i]+np.arange(shape[i]+1)*d[i]
        if not np.isfinite(edges).all() or np.any(np.diff(edges) <= 0):
            raise ValueError("grid edges must be finite and distinct")
        if np.any((points[:, i] < edges[0]) | (points[:, i] > edges[-1])):
            raise ValueError("beam points outside the selected face")
        cell = np.minimum(np.searchsorted(edges, points[:, i], side="right")-1, shape[i]-1)
        indices.append(cell)
        centers[:, i] = origin[i]+(cell+.5)*d[i]
        dims.append(shape[i])
        area *= d[i]
    watts = np.zeros(dims)
    np.add.at(watts, tuple(indices), powers)
    flux = watts/area
    if not np.isfinite(flux).all() or abs(math.fsum((flux*area).flat)-heat["total_W"]) > tolerance_W:
        raise ValueError("check deposited power against optical absorption")
    absorption = dict(axes=axes, frame=heat["frame"], source="Photonics beam point binning",
                      flux_W_m2=flux.tolist(), total_W=heat["total_W"], max_abs_error_W=tolerance_W)
    updated = dict(grid, faces={**faces, face: dict(bc, absorption=absorption)})
    shifted = np.average(centers-points, axis=0, weights=powers) if powers.sum() else None
    mapping = dict(face=face, axes=axes, patch_indices=np.column_stack(indices).tolist(),
                   normal_distance_m=gap.tolist(), mapped_W=math.fsum(watts.flat),
                   centroid_shift_m=None if shifted is None else shifted.tolist())
    return dict(case=dict(case, grid=updated), mapping=mapping, optical=audit)


def with_pulse(case, calculation, *, width_m, counts, layer_nodes, source, tolerance_J_m):
    """Assign each integrated optical layer once to an explicit thermal node."""
    data = calculation["input"]
    result = calculation["result"]
    if (case["kind"] != "thermal" or case.get("grid") is not None
            or case.get("extra_power_W") is not None or "pulse" in case.get("metadata", {})):
        raise ValueError("use a nodal thermal case without existing pulse or extra_power_W")
    if data["task"] not in ("pulse","polarpulse") or not isinstance(source,str) or not source.strip():
        raise ValueError("provide pulse or polarpulse and a source")
    if (not np.isfinite([width_m,tolerance_J_m]).all() or width_m <= 0 or tolerance_J_m < 0
            or "flux_unresolved" in result.get("warnings",[])):
        raise ValueError("check width, energy tolerance and optical flux resolution")
    dt = np.diff(np.asarray(case["times_s"],float))
    if (dt.ndim != 1 or not dt.size or not np.isfinite(dt).all() or min(dt) <= 0
            or len(counts) != len(dt) or any(type(i) is not int or i < 0 for i in counts)):
        raise ValueError("provide one nonnegative integer count per positive thermal interval")
    layers = data["stack"]["layers"]
    n = len(case["power_W"])
    loss = np.asarray(result["layer_J_m"],float)
    if (not layers or loss.shape != (len(layers),) or len(layer_nodes) != len(layers)
            or any(type(i) is not int or not 0 <= i < n for i in layer_nodes)):
        raise ValueError("assign one thermal node per optical layer in incident order")
    inc, refl, trans = [result[k]["energy_J_m"] for k in ("incident","reflected","transmitted")]
    absorbed = result["absorbed_J_m"]
    errors = [inc-refl-trans-absorbed, loss.sum()-absorbed, result["balance_error_J_m"]]
    if (not np.isfinite([inc,refl,trans,absorbed,*loss,*errors]).all()
            or inc <= 0 or min(refl,trans) < 0 or min(loss) < -tolerance_J_m
            or max(abs(e) for e in errors) > tolerance_J_m):
        raise ValueError("check incident, outgoing and layer pulse energy balance")
    # Correct only negative roundoff, retaining the raw ledger for review.
    per_pulse = np.maximum(loss,0)*width_m
    if abs(per_pulse.sum()/width_m-absorbed) > tolerance_J_m:
        raise ValueError("cumulative pulse roundoff exceeds energy tolerance")
    energy = np.outer(np.asarray(counts,float),per_pulse)
    watts = np.zeros((len(dt),n))
    np.add.at(watts.T,layer_nodes,(energy/dt[:,None]).T)
    if not np.isfinite(watts).all():
        raise ValueError("nonfinite interval power")
    audit = dict(source=source, optical_input=data, width_m=width_m, counts=counts,
                 layer_nodes=layer_nodes, layer_J_m=loss.tolist(), interval_layer_J=energy.tolist(),
                 tolerance_J_m=tolerance_J_m, balance_error_J_m=errors[0],
                 warnings=result.get("warnings",[]))
    return dict(case,extra_power_W=watts.tolist(),metadata=dict(case.get("metadata",{}),pulse=audit))


def beam_events(case, calculation, *, offsets_s, equivalent_s, duration_s,
                capacity_J_K, conductance_W_K, initial_rise_K, source,
                support_s=None, max_rate_per_s=None,
                tolerance_W=1e-10, tolerance_m=1e-9):
    """Turn audited surface absorption into one thermal impulse per sample.

    equivalent_s is the integral of relative incident power per sample.
    With per-ray supports, offsets are mean times. Optional ceilings
    bound the normalized power density, independent of equivalent_s.
    The user supplies the linear system on all assembly nodes in order.
    """
    from .assembly import _project

    audited = with_beam(case, calculation, tolerance_W=tolerance_W, tolerance_m=tolerance_m)
    model = audited["structure"]
    heat = audited["absorption"]
    points = heat["points_m"]
    t, widths = np.asarray(offsets_s), np.asarray(equivalent_s)
    if (not isinstance(source, str) or not source.strip()
            or any(a.shape != (len(points),) or a.dtype.kind not in "fiu"
                   or not np.isfinite(a).all() for a in (t, widths))
            or not np.isfinite(duration_s) or duration_s <= 0
            or np.any((t < 0) | (t > duration_s)) or np.any(widths < 0)):
        raise ValueError("provide provenance, valid offsets and nonnegative equivalent seconds")
    nodes = np.asarray(model["nodes_m"])
    if len(initial_rise_K) != len(nodes):
        raise ValueError("thermal state must follow assembly node order")
    cells = np.asarray(model["tetrahedra"])
    q, reports = [], []
    for x, power, width in zip(points, heat["power_W"], widths, strict=True):
        sample = dict(heat, points_m=[x], power_W=[power], total_W=power)
        report = _project(nodes, cells, model["frame"], case.get("tolerance_m", 1e-9),
                          sample, case["triangles"])
        q.append((width*np.array(report["nodal_power_W"])).tolist())
        reports.append(report)
    incident_heat = float(widths @ heat["power_W"])
    error = float(np.sum(q)-incident_heat)
    if not np.isfinite([incident_heat, error]).all() or abs(error) > tolerance_W*widths.sum():
        raise ValueError("check mapped beam energy")
    segment = dict(offsets_s=t.tolist(), duration_s=duration_s, impulses_J=q,
                   conductance_W_K=conductance_W_K)
    if support_s is not None:
        from .thermal_pulses import _array, _rate_mix
        support = _array(support_s, (len(t), 2), "beam time supports")
        lo, hi = support.T
        if np.any((lo < 0) | (lo > t) | (hi < t) | (hi > duration_s)):
            raise ValueError("each ray support must contain its mean within the segment")
        segment["support_s"] = support.tolist()
        if max_rate_per_s is not None:
            rate = _array(max_rate_per_s, (len(t),), "beam rate ceilings")
            if np.any(rate <= 0):
                raise ValueError("expected positive normalized rate ceilings")
            _rate_mix(lo, hi, t, rate)
            segment["max_rate_per_s"] = rate.tolist()
    elif max_rate_per_s is not None:
        raise ValueError("rate ceilings require ray supports")
    metadata = dict(audited["metadata"], beam_events=dict(
        source=source, equivalent_s=widths.tolist(), projections=reports,
        absorbed_J=incident_heat, balance_error_J=error))
    return dict(kind="thermal_pulses", initial_rise_K=initial_rise_K,
                capacity_J_K=capacity_J_K, segments=[segment], metadata=metadata)


def beam_series(*, case, calculations, schedule, face=None, tolerance_W=1e-10, tolerance_m=1e-9):
    """Apply checked beam results on successive intervals of a grid or assembly."""
    from . import solve

    times = np.asarray(case["times_s"], float)
    if (times.ndim != 1 or len(times) < 2 or not np.isfinite(times).all()
            or times[0] != 0 or np.any(np.diff(times) <= 0)):
        raise ValueError("times_s must increase from zero")
    if (not isinstance(calculations, dict) or not calculations
            or any(not isinstance(k, str) or not k.strip() or "/" in k for k in calculations)
            or not isinstance(schedule, list) or len(schedule) != len(times)-1
            or any(k is not None and k not in calculations for k in schedule)):
        raise ValueError("schedule needs one calculation name or null per interval")
    if case["kind"] == "thermal" and face is not None:
        maps = {k: beam_face(case=case, calculation=v, face=face,
                             tolerance_W=tolerance_W, tolerance_m=tolerance_m)
                for k, v in calculations.items()}
        optical = {k: v["optical"] for k, v in maps.items()}
        mappings = {k: v["mapping"] for k, v in maps.items()}
        grids = {k: v["case"]["grid"] for k, v in maps.items()}
        grid = next(iter(grids.values()))
        absorption = grid["faces"][face]["absorption"]
        dark = np.zeros_like(absorption["flux_W_m2"]).tolist()
        absorption["flux_W_m2"] = [
            dark if k is None else grids[k]["faces"][face]["absorption"]["flux_W_m2"]
            for k in schedule]
        absorption["total_W"] = [0. if k is None else mappings[k]["mapped_W"] for k in schedule]
        fields = solve(dict(case, grid=grid))
    elif case["kind"] == "assembly" and face is None:
        if case.get("absorption") is not None or case.get("power_scale") is not None:
            raise ValueError("reserve assembly triangles for the beam and omit primary power")
        structure = dict(case["structure"])
        if structure.pop("kind", "solid") != "solid":
            raise ValueError("use a solid structure")
        provenance = structure.pop("metadata", None)
        sources = dict(case.get("additional_sources") or {})
        optical = {}
        for name, calc in calculations.items():
            source = "beam_"+name
            if source in sources:
                raise ValueError(f"existing source {source}")
            heat, optical[name] = _checked_beam(calc, tolerance_W, tolerance_m)
            if heat["frame"] != structure["frame"]:
                raise ValueError("register the beam in the structure frame first")
            sources[source] = dict(triangles=case["triangles"],
                                   absorption=dict(heat, source=heat.get("source", name)),
                                   power_scale=[int(k == name) for k in schedule])
        fields = solve(dict(case, structure=structure, absorption=None, triangles=[],
                            additional_sources=sources, tolerance_m=case.get("tolerance_m", tolerance_m)))
        if provenance is not None:
            fields["structure_metadata"] = provenance
        mappings = {k: fields["additional_projections"]["beam_"+k] for k in calculations}
    else:
        raise ValueError("choose thermal with face or assembly with triangles")
    energy = []
    for dt, key in zip(np.diff(times), schedule):
        if key is None:
            energy.append(0.)
            continue
        watts = mappings[key]["mapped_W"]
        if abs(watts-calculations[key]["result"]["heat"]["total_W"]) > tolerance_W:
            raise ValueError(f"check mapped power for {key}")
        energy.append(float(dt*watts))
    history = np.asarray(fields["history_K"])
    return dict(fields=fields, optical=optical, mappings=mappings, schedule=schedule,
                absorbed_J=energy, total_absorbed_J=math.fsum(energy),
                rise_K=(history-history[0]).tolist())


def stack_requests(case):
    """Export one native Photonics beam per converged local film hit."""
    from copy import deepcopy
    tracking = case["metadata"]["retrace"]
    frame = case["structure"]["frame"]
    stacks = tracking["settings"].get("stacks", {})
    jobs = []
    for row in tracking["projections"]:
        name = row["beam"]
        if name not in stacks:
            continue
        for index, hit in enumerate(row["hits"]):
            if "blade" in hit:
                continue
            spec = stacks[name]
            if "by_band" in spec:
                spec = spec["by_band"][hit["band"]]
            stack = hit["stack"]
            ray = dict(wavelength_nm=spec["wavelength_nm"], angle_deg=stack["angle_deg"],
                       power_W=stack["incident_W"], polarization=spec.get("polarization", "s"), band="local",
                       point_m=[0., 0., 0.])
            # A point request uses a translated bench parallel to assembly axes.
            key = f"{frame}/{name}/{row['stage']}/{index}"
            request = dict(task="beam", summary=True, source=f"{spec['source']} ({key})",
                           stack=dict(incident_n=spec["ambient_n"], substrate_n=spec["substrate_n"],
                                      layers=stack["layers"]), rays=[ray])
            jobs.append(dict(frame=frame, origin_m=hit["point_m"], beam=name, stage=row["stage"],
                             ray=index, temperature_K=hit["temperature_K"], request=request,
                             expected_W={k: stack[k+"_W"] for k in ("reflected", "transmitted", "absorbed")}))
    if not jobs:
        raise ValueError("no local stack hits in this case")
    return deepcopy(jobs)


def check_stacks(case, calculations, *, tolerance_W=1e-10, tolerance_m=1e-10):
    """Compare returned single-ray native calculations with the local stack solution."""
    jobs = stack_requests(case)
    if len(calculations) != len(jobs):
        raise ValueError("supply one ordered calculation per stack hit")
    errors = []
    for job, calc in zip(jobs, calculations):
        if calc["input"] != job["request"]:
            raise ValueError("returned stack input differs from the request")
        heat, audit = _checked_beam(calc, tolerance_W, tolerance_m)
        if heat["frame"] != "bench":
            raise ValueError("return heat in the translated bench frame")
        band = calc["result"]["bands"]["local"]
        job["audit"] = audit
        job["difference_W"] = {k: band[k+"_W"]-v for k, v in job["expected_W"].items()}
        errors.extend(abs(v) for v in job["difference_W"].values())
    return dict(hits=jobs, max_error_W=max(errors), within=max(errors) <= tolerance_W)

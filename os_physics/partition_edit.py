"""Transfer independent material traces when an internal boundary moves."""
import argparse
import json

import numpy as np

from . import cad_reshape, rebuild_p1
from ._remap import _cells
from .overlap import _array


def _split(mesh, capacity):
    rebuild_p1._geometry(mesh, capacity)
    groups = {}
    for i, key in enumerate(zip(mesh["cell_bodies"], mesh["cell_regions"], strict=True)):
        if not all(isinstance(k, str) and k.strip() for k in key):
            raise ValueError("name each body and material")
        groups.setdefault(key, []).append(i)
    result = {}
    for (body, material), ids in groups.items():
        nodes, indices = np.unique(np.array(mesh["tetrahedra"])[ids], return_inverse=True)
        result[body, material] = dict(
            frame=mesh["frame"], nodes_m=np.array(mesh["nodes_m"], float)[nodes].tolist(),
            tetrahedra=indices.reshape(-1, 4).tolist(), cell_bodies=[body]*len(ids),
            cell_regions=[material]*len(ids), regions={body:material}, faces={},
            step_sha256=mesh.get("step_sha256"), nodes=nodes.tolist(), cells=ids)
    return result


def _flatten(table, parts):
    flat = {(k,m):v for k, group in table.items() for m,v in group.items()}
    if flat.keys() != parts.keys() or any(not g for g in table.values()):
        raise ValueError("match all body and material names")
    return flat


def _sample(point, mesh, state):
    selected = None
    replaced = set(mesh.get("replace_local",[]))
    cells, corners, _ = _cells(mesh)
    for i, tet in enumerate(corners):
        tail = np.linalg.solve((tet[1:]-tet[0]).T, point-tet[0])
        shape = np.r_[1-tail.sum(), tail]
        if shape.min() >= -1e-10:
            if not replaced:
                break
            if selected is not None and (selected[0] in replaced) != (i in replaced):
                raise ValueError("ambiguous point on replacement boundary")
            selected = i, shape
    else:
        if selected is None:
            return None
        i, shape = selected
    return dict(cell=mesh["cells"][i], shape=shape.tolist(),
                        temperature_K=float(shape @ np.asarray(state["temperature_K"])[cells[i]]),
                        displacement_m=(shape @ np.asarray(state["displacement_m"])[cells[i]]).tolist())


def solve(reference, rebuilt, *, fields, fill, capacity_J_m3K, reference_K,
          points=None, coverage_rtol=1e-8, energy=None, replace=None, replace_cells=None):
    """Cut and add in fixed material coordinates. Preserve two traces on shared nodes."""
    return _solve(reference,rebuilt,fields=fields,fill=fill,capacity_J_m3K=capacity_J_m3K,
                  reference_K=reference_K,points=points,coverage_rtol=coverage_rtol,energy=energy,replace=replace,replace_cells=replace_cells)


def _solve(reference,rebuilt,*,fields,fill,capacity_J_m3K,reference_K,points,
           coverage_rtol,energy,identity=False,parents=None,replace=None, replace_cells=None):
    frame = reference["frame"]
    if (frame != rebuilt["frame"] or not isinstance(frame,str) or not frame.strip()
            or not 0 < reference_K < np.inf or not 0 <= coverage_rtol < 1):
        raise ValueError("check frame, datum and tolerance")
    if identity and (reference != rebuilt or replace or replace_cells or parents is not None):
        raise ValueError("identity requires an unchanged mesh and stock")
    old, new = (_split(m, capacity_J_m3K) for m in (reference, rebuilt))
    if replace is None:
        replace = []
    if (not isinstance(replace,list) or any(not isinstance(pair,list) or len(pair)!=2
            or tuple(pair) not in old or tuple(pair) not in new for pair in replace)
            or len(set(map(tuple,replace)))!=len(replace) or replace and parents is not None):
        raise ValueError("replace distinct existing body-material pairs on explicit rebuild only")
    replaced = set(map(tuple,replace))
    if replace_cells is not None:
        if (parents is not None or not isinstance(replace_cells,list) or not replace_cells
                or any(type(i) is not int or not 0 <= i < len(rebuilt["tetrahedra"])
                       for i in replace_cells) or len(set(replace_cells))!=len(replace_cells)):
            raise ValueError("replace_cells requires distinct rebuilt tetrahedra on explicit edits")
        selected = set(replace_cells)
        for key, part in new.items():
            local = [i for i,j in enumerate(part["cells"]) if j in selected]
            if local:
                if key not in old or key in replaced:
                    raise ValueError("choose existing material without whole-region replacement")
                part["replace_local"] = local
    previous, added = _flatten(fields, old), _flatten(fill, new)
    carry = any("memory" in v for table in (previous,added) for v in table.values())
    if carry and not all("memory" in v for table in (previous,added) for v in table.values()):
        raise ValueError("supply memory for every material and fill")
    if energy is not None:
        if not carry:
            raise ValueError("energy audit requires material memory")
        names = {m for _,m in old.keys() | new.keys()}
        bodies = {b for b,_ in old.keys() | new.keys()}
        if (not names<=energy["material"].keys()
                or any(set(energy.get(k) or {})-bodies for k in
                       ("base_velocity_m_s","rotations","previous_rotations"))
                or set(energy.get("relaxation_laws") or {})-names):
            raise ValueError("check energy material and body names")
    reports, output, lineage = {}, {}, {}
    for key in sorted(old.keys() | new.keys()):
        body, material = key
        cap = capacity_J_m3K[material]
        if not 0 < cap < np.inf:
            raise ValueError("require positive volumetric capacity")
        if key in old:
            a = old[key]
            n = len(a["nodes"])
            src = previous[key]
            t = _array(src["temperature_K"], (n,), "temperature_K")
            u = _array(src["displacement_m"], (n,3), "displacement_m")
            if src["nodes"] != a["nodes"] or t.min() <= 0:
                raise ValueError("check source node IDs and temperatures")
        if key in new:
            b = new[key]
            temp = added[key]["temperature_K"]
            shift = _array(added[key]["displacement_m"], (3,), "fill displacement")
            if not 0 < temp < np.inf:
                raise ValueError("require positive fill temperature")
        if identity:
            cells, _, volumes = _cells(a)
            enthalpy = float(cap*(volumes @ (t[cells]-reference_K).mean(axis=1)))
            row = dict(before_J=enthalpy, removed_J=0., retained_J=enthalpy, added_J=0.,
                       after_J=enthalpy, imbalance_J=0., removed_m3=0.,
                       retained_m3=float(volumes.sum()), added_m3=0.)
            dest = dict(src)
        elif parents is not None:
            from ._partition_wear import restrict
            if carry:
                from ._partition_memory import _read
                if _read(src,a)[2]!=_read(added[key],None)[2]:
                    raise ValueError("match internal variables across each material edit")
            row,dest = restrict(a,b,src,t,u,cap,reference_K,parents)
        elif key in old and key in new and key not in replaced:
            row = cad_reshape.reshape(a,b, temperature_K=t, displacement_m=u,
                capacity_J_m3K=capacity_J_m3K, reference_K=reference_K,
                added_K={body:temp}, replace_cells=b.get("replace_local"), added_displacement_m={body:shift}, coverage_rtol=coverage_rtol)
            if "replace_local" in b:
                row["replace_cells"] = [b["cells"][i] for i in b["replace_local"]]
            dest = dict(nodes=b["nodes"], temperature_K=row.pop("initial_K"),
                        displacement_m=row.pop("displacement_m"))
        elif key in old and key not in replaced:
            cells, _, volumes = _cells(a)
            enthalpy = float(cap*(volumes @ (t[cells]-reference_K).mean(axis=1)))
            row = dict(before_J=enthalpy, removed_J=enthalpy, retained_J=0., added_J=0.,
                       after_J=0., imbalance_J=0., removed_m3=float(volumes.sum()),
                       retained_m3=0., added_m3=0.)
        else:
            volume = float(_cells(b)[2].sum())
            enthalpy = cap*volume*(temp-reference_K)
            row = dict(before_J=0., removed_J=0., retained_J=0., added_J=enthalpy,
                       after_J=enthalpy, imbalance_J=0., removed_m3=0.,
                       retained_m3=0., added_m3=volume)
            if key in replaced:
                cells, _, volumes = _cells(a)
                removed = float(cap*(volumes @ (t[cells]-reference_K).mean(axis=1)))
                row.update(replaced=True,before_J=removed,removed_J=removed,
                           removed_m3=float(volumes.sum()))
            dest = dict(nodes=b["nodes"], temperature_K=[temp]*len(b["nodes"]),
                        displacement_m=[shift.tolist() for _ in b["nodes"]])
        if carry and parents is None:
            from ._partition_memory import transfer
            if key in replaced:
                transfer(old,{},previous,added,key)
                memory = transfer({},new,previous,added,key)
            else:
                memory = transfer(old,new,previous,added,key)
            if key in new:
                dest["memory"] = memory
        if key in new:
            output.setdefault(body, {})[material] = dest
        if energy is not None:
            from ._partition_energy import audit
            row["energy"] = audit(key,old,new,previous,added,output,row,reference_K,**energy)
        row.update(source_cells=old.get(key, {}).get("cells", []),
                   target_cells=new.get(key, {}).get("cells", []))
        reports.setdefault(body, {})[material] = row

    for name, site in (points or {}).items():
        key = body, material = site["body"], site["material"]
        point = _array(site["point_m"], (3,), "point_m")
        before = _sample(point, old[key], previous[key]) if key in old else None
        after = _sample(point, new[key], output[body][material]) if key in new else None
        status = (("retained" if after else "removed") if before else
                  ("added" if after else "missing"))
        if before and after and (key in replaced or after["cell"] in (replace_cells or [])):
            status = "replaced"
        lineage[name] = dict(site, status=status, before=before, after=after)
    return dict(frame=frame, reference_K=reference_K, fields=output, lineage=lineage,
                materials=reports, step_sha256=[m.get("step_sha256") for m in (reference,rebuilt)],
                totals={k:sum(row[k] for group in reports.values() for row in group.values())
                        for k in ("before_J","removed_J","retained_J","added_J","after_J",
                                  "imbalance_J","removed_m3","retained_m3","added_m3")})


def sequence(*, reference, fields, capacity_J_m3K, reference_K, edits,
             points=None, coverage_rtol=1e-8, surfaces=None, gauges=None):
    """Advance named material fields through cuts, optionally ingesting solved states."""
    return _sequence(reference,fields,capacity_J_m3K,reference_K,edits,points,coverage_rtol,surfaces=surfaces,gauges=gauges)


def _sequence(reference,fields,capacity_J_m3K,reference_K,edits,points=None,
              coverage_rtol=1e-8,previous=None,surfaces=None,gauges=None,_sweep=None):
    from . import partition_surfaces
    from math import fsum
    from .history_compare import material_history, _number

    if not edits:
        raise ValueError("give at least one partition edit")
    history = []
    for step in edits:
        t = _number(step["time_s"])
        if (set(step)-{"time_s","identity","registration","rebuilt","fill","solved","advance","energy","retreat","replace","replace_cells","radial_origins_m","sweep_coverage"} or
                previous is not None and t<=previous["time_s"]):
            raise ValueError("use ordered partition edit times and known keys")
        selection = {}
        if "sweep_coverage" in step:
            from ._partition_sweeps import select
            selection = select(step,gauges)
        sweep_limits = {}
        if "radial_origins_m" in step:
            from .overlap import _array
            caps = {(step.get("advance",{}).get("follower") or {}).get("skins",{}).get(body)
                    for body in step.get("retreat",[])}
            for name,origin in step["radial_origins_m"].items():
                if name not in (gauges or {}) and name not in caps.intersection(surfaces or {}):
                    raise ValueError("name a gauge or retreat patch for radial mapping")
                if not isinstance(origin,dict):
                    _array(origin,(3,),"radial origin")
                elif "max_sweep_pair_sum_m3" in origin:
                    limit = _number(origin["max_sweep_pair_sum_m3"])
                    if name not in (gauges or {}) or limit<0:
                        raise ValueError("give nonnegative max_sweep_pair_sum_m3 for a gauge")
                    sweep_limits[name] = limit
        state = step.get("solved")
        interval = None
        if "advance" in step:
            from ._partition_step import advance
            if previous is None or state is not None:
                raise ValueError("choose advance or solved between edits")
            inputs = step["advance"]
            if "surface_loads" in inputs:
                inputs = partition_surfaces.compile_loads(reference,surfaces,inputs)
            interval = advance(reference,fields,capacity_J_m3K,reference_K,
                               t-previous["time_s"],skin_history=previous.get("skin_history"),
                               _sweep=_sweep,**inputs)
            state = dict(fields=interval["fields"],source=interval["source"])
        if state is not None:
            if (previous is None or set(state)!={"fields","source"} or
                    not isinstance(state["source"],str) or not state["source"].strip()):
                raise ValueError("give sourced fields between edits")
            if (any("memory" in v for group in fields.values() for v in group.values())
                    and not all("memory" in v for group in state["fields"].values() for v in group.values())):
                raise ValueError("missing solved memory")
            fields = state["fields"]
        if ("retreat" in step)==("rebuilt" in step):
            raise ValueError("choose a rebuilt mesh or wear retreat")
        if "retreat" in step:
            from . import _partition_wear
            retreat = _partition_wear.retreat(reference,step["retreat"],interval,surfaces)
            rebuilt = retreat["rebuilt"]
        else:
            rebuilt = step["rebuilt"]
        if step.get("radial_origins_m"):
            from ._partition_radial import resolve
            step = dict(step,radial_origins_m={
                name:resolve(reference,rebuilt,name,
                             {k:v for k,v in value.items() if k!="max_sweep_pair_sum_m3"},
                             retreat if "retreat" in step else None)
                if isinstance(value,dict) else value
                for name,value in step["radial_origins_m"].items()})
        energy = step.get("energy")
        if energy=="follow":
            if not interval or "skin_history" not in interval:
                raise ValueError("follow energy requires a carried follower interval")
            a = step["advance"]
            skin = interval["skin_history"]
            energy = dict(material=a["material"],relaxation_laws=a["follower"].get("relaxation_laws"),
                **{k:skin[k] for k in ("base_velocity_m_s","rotations","previous_rotations",
                                       "rotation_dt_s") if k in skin})
        result = _solve(reference,rebuilt,fields=fields,fill=step["fill"],
                       capacity_J_m3K=capacity_J_m3K,reference_K=reference_K,
                       points=points,coverage_rtol=coverage_rtol,energy=energy,
                       identity=step.get("identity", False), replace=step.get("replace"),replace_cells=step.get("replace_cells"),
                       parents=retreat["parent_cells"] if "retreat" in step else None)
        if "retreat" in step:
            _partition_wear.audit(result,retreat)
            result["retreat"] = retreat
        if gauges is not None:
            from ._partition_gauges import track
            result["gauges"] = track(reference,rebuilt,result["fields"],gauges,step,previous,selection)
            if selection:
                from ._partition_sweeps import coverage
                result["sweep_coverage"] = coverage(selection,result["gauges"],**step["sweep_coverage"])
            for name,limit in sweep_limits.items():
                audit = result["gauges"][name]["sweep_overlap"]
                audit["max_sweep_pair_sum_m3"] = limit
                if audit["unresolved"]:
                    raise ValueError(f"unresolved sweep overlap on {name}, inspect gauge without limit")
                if audit["pair_sum_m3"]>limit:
                    raise ValueError(f"sweep overlap on {name} sums to {audit['pair_sum_m3']} m3, "
                                     f"exceeds {limit} m3, check radial centers")
        if surfaces is not None:
            from ._partition_facets import measure
            result["surfaces"] = partition_surfaces.trace(reference,rebuilt,surfaces,step,result.get("retreat"))
            measure(rebuilt,result["fields"],result["surfaces"])
            if interval and "skin_history" in interval and "surface_loads" in step["advance"]:
                columns = {r["pair"][0]:r["columns"] for r in result["surfaces"].values() if "columns" in r}
                if columns:
                    interval["skin_history"]["columns"] = columns
            rebuilt = partition_surfaces.attach(rebuilt,result["surfaces"])
        if "registration" in step:
            result["registration"] = step["registration"]
        change = result["totals"]["before_J"]-previous["totals"]["after_J"] if previous is not None else 0.
        history.append(dict(result,time_s=t,intervening_J=change,
                            intervening_source=state["source"] if state is not None else None))
        if interval is not None:
            history[-1]["interval"] = interval
            if "skin_history" in interval:
                history[-1]["skin_history"] = interval.pop("skin_history")
                if step.get("replace_cells"):
                    history[-1]["skin_history"]["replace_cells"] = step["replace_cells"]
                if step.get("replace"):
                    history[-1]["skin_history"]["replaced"] = step["replace"]
        previous = history[-1]
        reference,fields = rebuilt,result["fields"]
    totals = {k:fsum(row["totals"][k] for row in history)
              for k in ("removed_J","added_J","removed_m3","added_m3")}
    totals.update(before_J=history[0]["totals"]["before_J"],
                  after_J=history[-1]["totals"]["after_J"],
                  intervening_J=fsum(row["intervening_J"] for row in history))
    totals["imbalance_J"] = fsum([totals["after_J"],-totals["before_J"],
                                  totals["removed_J"],-totals["added_J"],-totals["intervening_J"]])
    return dict(frame=reference["frame"],reference_K=reference_K,totals=totals,history=history,
                lineage={key:material_history(history,point=key) for key in points or {}})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=argparse.FileType("r", encoding="utf-8"))
    print(json.dumps(solve(**json.load(parser.parse_args().job)), allow_nan=False))

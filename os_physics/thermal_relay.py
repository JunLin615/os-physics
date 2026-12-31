"""Coherent two-way propagation between thermally deforming thin pupils."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from . import project, pupil_pose, pupil_train
from .facet_paths import _complex, _pairs


def _plane(field, grid, wavelength):
    return dict(ex=_pairs(field[...,0]),ey=_pairs(field[...,1]),field_unit_v_m=1,
                wavelength_nm=wavelength,dx_nm=grid["dx_nm"],dy_nm=grid["dy_nm"])


def _hop(source, plane, frame, target, reverse=False, normal=False, window=None):
    from os_photonics.aperture_path import _path
    if reverse:
        # Reverse chart normal while keeping the same physical sample positions.
        v = np.array(frame["v"])
        origin = frame["origin_nm"]+(len(plane["ex"])-1)*plane["dy_nm"]*v
        frame = dict(frame,v=(-v).tolist(),origin_nm=origin.tolist())
        plane = dict(plane,ex=plane["ex"][::-1],ey=(-np.array(plane["ey"])[::-1]).tolist())
    wave = _path(source=source,plane=plane,frame=frame,steps=[target],window=window)["steps"][0]
    shape = tuple(target["shape"] if window is None else window[1])
    components = [_complex(wave["plane"][k],shape) for k in ("ex","ey")]
    if normal:
        # Use signed Z0 H in the receiving chart. Both directions then have
        # the same power form and residual units as E.
        scale = -376.730313 if reverse else 376.730313
        components.extend(scale*_complex(wave["H_A_m"][k],shape) for k in "xy")
    return np.stack(components,axis=-1)


def _tiles(cache, remaining, rows, source, plane, frame, target, reverse=False, normal=False):
    """Cache completed receiver rows, preserving global sample coordinates."""
    if rows is None:
        return _hop(source,plane,frame,target,reverse,normal)
    name = _digest([source,plane,frame,target,reverse,normal])
    saved = cache.setdefault(name,[])
    height,width = target["shape"]
    while len(saved)<height:
        if not remaining[0]:
            return None
        block = [min(rows,height-len(saved)),width]
        wave = _hop(source,plane,frame,target,reverse,normal,([len(saved),0],block))
        saved.extend(_pairs(wave))
        remaining[0] -= 1
    return _complex(saved,(height,width,4 if normal else 2))


def _scatter(front, back, absorption, reflection, phase, coverage):
    # A reciprocal symmetric splitter with opposite face displacement phases.
    # Transmission occupies only the clear part. Reflection uses the actual
    # integrated phasor there. Missing spatial modes do not heat the sheet.
    t = np.sqrt(1-absorption-reflection)*coverage[...,None]
    r = 1j*np.sqrt(reflection)*phase[...,None]
    return t*front-r.conj()*back,r*front+t*back


def _watts(field, grid):
    if field.shape[-1]==4:
        ex,ey,hx,hy = np.moveaxis(field,-1,0)
        density = (ex*hy.conj()-ey*hx.conj()).real
    else:
        density = (abs(field)**2).sum(axis=-1)
    return density*grid["dx_nm"]*grid["dy_nm"]*1e-18/(2*376.730313)


def _digest(data):
    return hashlib.sha256(json.dumps(data,sort_keys=True,allow_nan=False).encode()).hexdigest()


def mask_triangles(masks, receiver, poses):
    """Map rigid masks from cold world metres into the receiving material chart."""
    def pose(name):
        if name is None:
            return np.eye(3), np.zeros(3)
        if name not in poses:
            raise ValueError(f"unknown sheet {name}")
        row = poses[name]
        return np.asarray(row["rotation"]), np.asarray(row["translation_m"])

    r, t = pose(receiver)
    result = []
    for mask in masks:
        xyz = np.asarray(mask["triangles_m"], float)
        if (set(mask)-{"triangles_m", "owner"} or xyz.ndim != 3 or xyz.shape[1:] != (3,3)
                or not len(xyz) or not np.isfinite(xyz).all()):
            raise ValueError("give finite world mask triangles in metres and optional sheet owner")
        a, b = pose(mask.get("owner"))
        result.extend(((xyz @ a.T + (b-t)) @ r).tolist())
    return result


def _two_screens(packet, source, probe, powers, station, masks, name, poses):
    """Use one thermal load vector for both incident apertures."""
    if "blockers_m" in station or set(masks)-{"front","back"}:
        raise ValueError("directional_masks needs front/back masks without station blockers_m")
    sides = [dict(station, blockers_m=mask_triangles(masks.get(k,[]),name,poses))
             for k in ("front","back")]
    if station.get("thermal_rounds"):
        for i, side in enumerate(sides):
            side["_opposite"] = sides[1-i]["blockers_m"]
    # The first pass assembles the front flux. The back solve sees both.
    # Re-evaluate the front phase on that same combined load.
    loads = {}
    pupil_train._screen(packet,source,probe,powers[0],shared=({},loads),visit=0,**sides[0])
    back = pupil_train._screen(packet,source,probe,powers[1],shared=(loads,loads),visit=1,**sides[1])
    front = pupil_train._screen(packet,source,probe,powers[0],shared=(loads,{}),visit=0,**sides[0])
    return dict(front=front,back=back,triangles_m=[s["blockers_m"] for s in sides])


def _phasor(screen):
    return np.sqrt(screen["mode_fraction"])*np.exp(
        1j*np.asarray([[0 if v is None else v for v in row] for row in screen["phase_rad"]]))


def solve(*, packet, source, drives, sheets, iterations, tolerance_V_m, tolerance_W,
          checkpoint=None, normal_flux=False, tile_rows=None, tile_budget=None, follow_pose=False, history_limit=None, detector=None):
    """Run in memory, including when invoked by a saved project."""
    return solve_cached(**locals())


def solve_cached(*, packet, source, drives, sheets, iterations, tolerance_V_m, tolerance_W,
          checkpoint=None, normal_flux=False, tile_rows=None, tile_budget=None, follow_pose=False, history_limit=None,
          field_cache=None, detector=None):
    """Simultaneous fixed point on both incoming tangential fields in V/m."""
    if (not drives or not sheets or type(iterations)!=int or iterations<1 or
            not 0<tolerance_W<np.inf or not 0<tolerance_V_m<np.inf):
        raise ValueError("check sources, sheets, iteration budget and positive tolerances")
    key = _digest([packet,source,drives,sheets,tolerance_V_m,tolerance_W])
    if type(follow_pose)!=bool or (history_limit is not None and
            (type(history_limit)!=int or history_limit<1)):
        raise ValueError("use boolean follow_pose and positive history_limit")
    if follow_pose or history_limit:
        key = _digest([key,follow_pose,history_limit])
    if type(normal_flux)!=bool:
        raise ValueError("normal_flux must be boolean")
    if normal_flux:
        key = _digest([key,"normal_flux"])
    blocked = field_cache is not None and "source_rows" in field_cache
    receiver = (field_cache or {}).get("receiver_rows")
    archive = None
    tail = None
    if field_cache is not None and "solution_rows" in field_cache:
        from . import relay_archive as db
        size = field_cache["solution_rows"]
        if type(size)!=int or size<1 or not receiver:
            raise ValueError("solution_rows requires positive row counts and receiver_rows")
        archive = dict(size=size,kernel=db.kernel())
    if field_cache is not None and "receiver_rows" in field_cache:
        from . import relay_receiver
        if not blocked or type(receiver)!=int or receiver<1:
            raise ValueError("receiver_rows requires positive row counts and source_rows")
        key = _digest([key,"receiver-1",receiver])
    if field_cache is not None:
        from . import relay_field, relay_blocks
        if (not normal_flux or tile_rows is not None or tile_budget is not None or
                set(field_cache)-{"root","revision","block_rows","launch","source_rows","receiver_rows","solution_rows"} or
                not {"root","revision"} <= set(field_cache)):
            raise ValueError("field_cache requires normal_flux, root, revision and no tile budget")
        key = _digest([key, "relay-2", field_cache["revision"]])
        disk = dict(source=source, revision=field_cache["revision"],
                    block_rows=field_cache.get("block_rows",32))
        if blocked:
            if not isinstance(disk["revision"],str) or not disk["revision"].strip():
                raise ValueError("name the relay revision")
            if "launch" in field_cache:
                raise ValueError("use rows_key drives instead of a relay-2 launch with source_rows")
            root, rows = field_cache["root"],disk["block_rows"]
            disk.update(kernel_id=relay_blocks.kernel(),source_rows=field_cache["source_rows"])
            key = _digest([key,"blocks-1",disk["source_rows"],disk["kernel_id"]])
    if not receiver and any("rear_depth_m" in sheet for sheet in sheets):
        raise ValueError("rear_depth_m requires receiver_rows")
    if any("matched_bulk" in sheet for sheet in sheets):
        from . import relay_bulk
        if not receiver or any("rear_depth_m" not in sheet or sheet["reflectance"]!=0
                               for sheet in sheets if "matched_bulk" in sheet):
            raise ValueError("matched_bulk requires receiver_rows, rear_depth_m and zero reflectance")
    if archive:
        archive.update(revision=disk["revision"],relay=disk["kernel_id"])
        key = _digest([key,archive,detector])
    wavelength = drives[0]["plane"]["wavelength_nm"]
    grids = [s["grid"] for s in sheets]
    if any(set(g)-{"frame","shape","dx_nm","dy_nm","subcells"} for g in grids):
        raise ValueError("grid must contain geometry and optional source subdivision only")
    if len({s["station"]["pick"]["instance"] for s in sheets})!=len(sheets):
        raise ValueError("use one sheet per independent thermal body")
    if (tile_rows is not None or tile_budget is not None) and any(
            type(x)!=int or x<1 for x in (tile_rows,tile_budget)):
        raise ValueError("supply positive integer tile_rows and tile_budget")
    cache = {}
    remaining = [tile_budget]
    history = []
    incoming = None
    screens = []
    moving_masks = any(s.get("masks") or s.get("directional_masks") for s in sheets)
    if moving_masks and not follow_pose:
        raise ValueError("relative masks require follow_pose")
    poses = {s["station"]["pick"]["instance"]: dict(rotation=np.eye(3).tolist(),
             translation_m=[0.]*3) for s in sheets}
    completed = 0

    def empty_fields():
        if blocked:
            # Dark boundaries have no backing file and consume one scalar.
            return [[np.broadcast_to(0j,(*g["shape"],4)) for _ in range(2)] for g in grids]
        return [np.zeros((2,*g["shape"],4 if normal_flux else 2),complex) for g in grids]

    if checkpoint is not None:
        state = checkpoint["state"]
        if state["job"]!=key or _digest(state)!=checkpoint["digest"]:
            raise ValueError("relay inputs or restart changed")
        if moving_masks:
            poses = state["poses"]
        cache = {k:list(v) for k,v in state.get("tiles",{}).items()}
        history = list(state["history"])
        screens = list(state.get("screens",[]))
        completed = state.get("completed",len(history))
        if archive:
            tail = state["history_key"]
            for record in db.history(root,tail):
                if record["job"]!=key:
                    raise ValueError("relay archive job changed")
                for sheet in record["sheets"]:
                    db.verify(root,db.load(root,sheet["solution_key"]))
                    for direction in ("forward","reverse"):
                        relay_blocks.load(root,sheet[direction]["rows_key"])
                    for ref in sheet["receiver_keys"]:
                        relay_blocks.load(root,ref,5)
                for ref in record["heat_keys"]:
                    relay_blocks.load(root,ref,1)
        if receiver:
            for record in history:
                for ref,grid in zip(record["heat_keys"],grids,strict=True):
                    if relay_blocks.load(root,ref,1).shape != (*grid["shape"],1):
                        raise ValueError("receiver heat history shape changed")
        if blocked:
            incoming = empty_fields()
            for pair,refs in zip(incoming,state["incoming_keys"],strict=True):
                for side,ref in enumerate(refs):
                    if ref is not None:
                        pair[side] = relay_blocks.load(root,ref,4)
        elif state["incoming"] is not None:
            incoming = [_complex(v,(2,*g["shape"],4 if normal_flux else 2))
                        for v,g in zip(state["incoming"],grids,strict=True)]

    def pause():
        state = dict(job=key,tiles=cache,history=history,screens=screens,completed=completed,
                     incoming=None if incoming is None else [_pairs(x) for x in incoming])
        if moving_masks:
            state["poses"] = poses
        return dict(source=source,converged=False,history=history,partial_sweep=True,
                    checkpoint=dict(state=state,digest=_digest(state)))

    def propagate(plane, frame, target, reverse=False):
        if blocked:
            return relay_blocks.propagate(root,drives=[dict(plane=plane,frame=frame)],
                                          target=target,reverse=reverse,**disk)[0]
        if field_cache is not None:
            return relay_field.cached(field_cache["root"], drives=[dict(plane=plane, frame=frame)],
                                      target=target, reverse=reverse, **disk)[0]
        return _tiles(cache,remaining,tile_rows,source,plane,frame,target,reverse,normal_flux)

    def illumination(target):
        if blocked:
            wave,branch = relay_blocks.propagate(root,drives=drives,target=target,**disk)
            power = sum(float(_watts(wave[i:i+rows],target).sum()) for i in range(0,len(wave),rows))
            return wave,branch,power,set()
        if field_cache is not None:
            if "launch" in field_cache and target == grids[0]:
                wave, branch = relay_field.read(field_cache["launch"], drives=drives,
                                                target=target, **disk)
            else:
                wave, branch = relay_field.cached(field_cache["root"], drives=drives,
                                                  target=target, **disk)
            return wave,branch,float(_watts(wave,target).sum()),set()
        fields = []
        for drive in drives:
            plane = drive["plane"]
            angle = drive.get("phase_rad",0.)
            if plane.get("n",1)!=1 or plane["wavelength_nm"]!=wavelength or not np.isfinite(angle):
                raise ValueError("match coherent vacuum sources")
            wave = _tiles(cache,remaining,tile_rows,source,plane,drive["frame"],target,normal=normal_flux)
            if wave is None:
                return None
            fields.append(wave*np.exp(1j*angle))
        drive_keys = {_digest([source,d["plane"],d["frame"],target,False,normal_flux])
                      for d in drives} if tile_rows else set()
        launch = sum(fields)
        individual = [float(_watts(f,target).sum()) for f in fields]
        power = float(_watts(launch,target).sum())
        return launch,individual,power,drive_keys

    if incoming is None or not follow_pose:
        light = illumination(grids[0])
        if light is None:
            return pause()
        launch,individual,power,drive_keys = light
    if incoming is None:
        incoming = empty_fields()
        incoming[0][0] = launch

    for _ in range(iterations):
        next_fields = empty_fields()
        targets = []
        results = []
        updated = {}
        losses = []
        for i,(spec,grid,(front,back)) in enumerate(zip(sheets,grids,incoming)):
            station = spec["station"]
            name = station["pick"]["instance"]
            if spec.get("masks"):
                if "blockers_m" in station:
                    raise ValueError("use masks or material blockers_m")
                station = dict(station, blockers_m=mask_triangles(spec["masks"], name, poses))
            a,r = station["absorptance"],spec["reflectance"]
            if (not 0<=a<=1 or not 0<=r<=1-a or not station.get("coherent_cells")
                    or station.get("retain_modes")):
                raise ValueError("require passive scalar powers and finite coherent cells without mode export")
            if receiver:
                row,loss = relay_receiver.receive(root,receiver,packet,source,spec,station,
                                                  poses,(front,back),wavelength,archive)
                results.append(row)
                losses.append(loss)
            else:
                if blocked:
                    front_W,back_W = (relay_blocks.flux(x,grid,rows) for x in (front,back))
                else:
                    front_W,back_W = _watts(front,grid),_watts(back,grid)
                if min(front_W.min(),back_W.min())<0:
                    raise ValueError("local reverse flux cannot drive a passive scalar absorber")
                watts = front_W+back_W
                # The probe with Ex=1 measures the complex reflected constant mode
                # including the area factor. Heat follows the two actual illuminations.
                probe = np.broadcast_to(np.array([1,0],complex),(*front.shape[:2],2))
                directional = spec.get("directional_masks")
                if directional and i == len(screens):
                    screens.append(_two_screens(packet,source,_plane(probe,grid,wavelength),
                        (front_W,back_W),station,directional,name,poses))
                if i == len(screens):
                    screens.append(pupil_train._screen(packet,source,_plane(probe,grid,wavelength),
                                                       watts,**station))
                hot = screens[i]["front"] if directional else screens[i]
                rear = screens[i]["back"] if directional else hot
                screen = hot["screen"]
                coverage = np.asarray(hot["audit"]["coverage"])
                rear_area = np.asarray(rear["audit"]["coverage"])
                phase = _phasor(screen)
                clear = front_W*coverage+back_W*rear_area if directional else watts*coverage
                if blocked:
                    forward,reverse,powers = relay_blocks.scatter(root,rows,front,back,a,r,phase,
                        coverage,_phasor(rear["screen"]) if directional else None,rear_area,grid,wavelength)
                    forward_W,reverse_W = powers
                    unresolved = float((clear*(1-a)).sum()-powers.sum())
                else:
                    if directional:
                        p1,m1 = _scatter(front,0,a,r,phase,coverage)
                        p2,m2 = _scatter(0,back,a,r,_phasor(rear["screen"]),rear_area)
                        plus,minus = p1+p2,m1+m2
                    else:
                        plus,minus = _scatter(front,back,a,r,phase,coverage)
                    forward_W,reverse_W = _watts(plus,grid),_watts(minus,grid)
                    unresolved = float((clear*(1-a)-(forward_W+reverse_W)).sum())
                    forward,reverse = _plane(plus,grid,wavelength),_plane(minus,grid,wavelength)
                audit = hot["audit"]
                losses.append(((clear*a) if directional else watts*a*coverage).tolist())
                absorbed = audit["absorbed_W"]+(rear["audit"]["absorbed_W"] if directional else 0)
                results.append(dict(solution=hot["solution"],phase_rad=screen["phase_rad"],
                    coverage=coverage.tolist(),absorbed_W=absorbed,
                    thermal_mapping_error_W=audit["thermal_increment_W"]-absorbed,
                    back_W=float(back_W.sum()),front_W=float(front_W.sum()),
                    blocked_W=float((watts-clear).sum()),unresolved_modes_W=unresolved,
                    forward=forward,reverse=reverse))
                if directional:
                    results[i].update(front_absorbed_W=audit["absorbed_W"],
                        back_absorbed_W=rear["audit"]["absorbed_W"],
                        back_mapping_error_W=rear["audit"]["thermal_mapping_error_W"],
                        back_coverage=rear_area.tolist(),
                        back_phase_rad=rear["screen"]["phase_rad"],
                        directional_triangles_m=screens[i]["triangles_m"],
                        front_blocked_W=float((front_W*(1-coverage)).sum()),
                        back_blocked_W=float((back_W*(1-rear_area)).sum()))
                if normal_flux:
                    results[i].update(forward_W=float(forward_W.sum()),reverse_W=float(reverse_W.sum()),
                                      front_pixel_W=front_W.tolist(),back_pixel_W=back_W.tolist())
            if follow_pose:
                selection = results[i]["solution"]["selection"]
                pose = selection["observation"]["history"][selection["index"]]
                updated[name] = {k:pose[k] for k in ("rotation", "translation_m")}
                if spec.get("masks"):
                    results[i]["mask_in_material_m"] = station["blockers_m"]
                fitted = pupil_pose.solve(frame=grid["frame"],rotation=pose["rotation"],
                    translation_m=pose["translation_m"], **{k:station[k] for k in ("origin_m","u","v")})
                results[i]["registration"] = fitted
                targets.append(dict(grid,frame=fitted["frame"]))
            else:
                targets.append(grid)
        exits = list(targets)
        for i,sheet in enumerate(sheets):
            if "matched_bulk" in sheet:
                exits[i] = relay_bulk.rear(targets[i],sheet["rear_depth_m"])
                relay_bulk.transmit(root,results[i],targets[i],exits[i],disk)
        if follow_pose:
            light = illumination(targets[0])
            if light is None:
                return pause()
            launch,individual,power,drive_keys = light
        next_fields[0][0] = launch
        for i,grid in enumerate(targets):
            if i+1<len(sheets):
                wave = propagate(results[i]["forward"],exits[i]["frame"],targets[i+1])
                if wave is None:
                    return pause()
                next_fields[i+1][0] = wave
            if i:
                wave = propagate(results[i]["reverse"],grid["frame"],exits[i-1],True)
                if wave is None:
                    return pause()
                next_fields[i-1][1] = wave
        if blocked:
            change = max(float(abs(x[j:j+rows]-y[j:j+rows]).max())
                         for old,new in zip(incoming,next_fields) for x,y in zip(old,new)
                         for j in range(0,len(x),rows))
        else:
            change = max(float(abs(x-y).max()) for x,y in zip(incoming,next_fields))
        if receiver:
            heat = None if not history else sum(relay_receiver.delta(root,x,y,receiver)
                for x,y in zip(history[-1]["heat_keys"],losses,strict=True))
            history.append(dict(residual_V_m=change,change_W=heat,heat_keys=losses))
        else:
            heat = None if not history else sum(float(abs(np.subtract(x,y)).sum())
                       for x,y in zip(history[-1]["pixel_heat_W"],losses))
            history.append(dict(residual_V_m=change,change_W=heat,pixel_heat_W=losses))
        screens = []
        completed += 1
        if history_limit:
            history = history[-history_limit:]
        cache = {k:cache[k] for k in drive_keys}
        poses = updated
        incoming = next_fields
        converged = change<=tolerance_V_m and heat is not None and heat<=tolerance_W
        if archive:
            saved = [{k:v for k,v in result.items() if k!="solution"} for result in results]
            record = dict(history[-1],job=key,previous=tail,completed=completed,
                          sheets=saved,converged=converged,launched_W=power)
            if detector is not None:
                record["detector"] = readout(dict(sheets=results,source=source,
                                                   converged=converged),**detector)
            tail = db.store(root,record)
        if converged:
            break
    # Signed gap differences include clipping, discretization and any unfinished iteration.
    gaps = []
    for left,right in zip(results,results[1:]):
        def emitted(row,side):
            if normal_flux:
                return row[side+"_W"]
            p = row[side]
            return float(sum(np.square(p[k]).sum() for k in ("ex","ey"))*
                         p["dx_nm"]*p["dy_nm"]*1e-18/(2*376.730313))
        gaps.append(dict(forward_W=emitted(left,"forward")-right["front_W"],
                         reverse_W=emitted(right,"reverse")-left["back_W"]))
    report = dict(gap_difference=gaps,source=source,branch_W=individual,launched_W=power,
                  interference_W=power-sum(individual),sheets=results,history=history,converged=converged)
    if archive:
        report.update(history_key=tail,completed=completed)
    if detector is not None:
        report["detector"] = record["detector"] if archive else readout(report,**detector)
    if normal_flux:
        report["normal_flux"] = True
    if history_limit:
        report["completed"] = completed
    if not converged:
        state = dict(job=key,history=history)
        if archive:
            state.update(history_key=tail,completed=completed)
        if blocked:
            state["incoming_keys"] = [[Path(x.filename).stem if isinstance(x,np.memmap) else None
                                       for x in pair] for pair in incoming]
        else:
            state["incoming"] = [_pairs(x) for x in incoming]
        if history_limit:
            state["completed"] = completed
        if tile_rows:
            state["tiles"] = cache
        if moving_masks:
            state["poses"] = poses
        report["checkpoint"] = dict(state=state,digest=_digest(state))
    return report


def readout(report, *, near, far, origin_m, direction, axes, baseline_m, spot=None):
    """Observe two steady relay skins with an independent fixed, passive probe."""
    from . import ray_monitor
    if near==far or any(type(i)!=int or not 0<=i<len(report["sheets"]) for i in (near,far)):
        raise ValueError("give two distinct valid sheet indices for near and far")

    def face(i):
        selected = report["sheets"][i]["solution"]["selection"]
        obs = selected["observation"]
        row = obs["history"][selected["index"]]
        return dict(obs,history=[dict(row,index=0,time_s=0.)])

    left,right = face(near),face(far)
    result = ray_monitor.solve(near=left,far=right,frame=left["frame"],source=report["source"],
        origin_m=origin_m,direction=direction,axes=axes,baseline_m=baseline_m,spot=spot)
    return dict(result,steady=True,relay_converged=report["converged"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    parser.add_argument("--resume",type=Path)
    parser.add_argument("--field-cache")
    parser.add_argument("--launch")
    parser.add_argument("--revision")
    parser.add_argument("--block-rows",type=int,default=32)
    parser.add_argument("--source-rows",type=int)
    parser.add_argument("--receiver-rows",type=int)
    parser.add_argument("--solution-rows",type=int)
    args = parser.parse_args()
    if args.solution_rows is not None and args.receiver_rows is None:
        parser.error("--solution-rows requires --receiver-rows")
    if args.receiver_rows is not None and args.source_rows is None:
        parser.error("--receiver-rows requires --source-rows")
    state = project.loads(args.resume.read_text())["checkpoint"] if args.resume else None
    case = project.loads(args.job.read_text())
    if "field_cache" in case or ((args.launch or args.revision or args.source_rows is not None) and not args.field_cache):
        parser.error("supply cache paths using --field-cache and --revision")
    if args.field_cache:
        if not args.revision:
            parser.error("name a field revision")
        case["field_cache"] = dict(root=args.field_cache, revision=args.revision,block_rows=args.block_rows)
        if args.source_rows is not None:
            case["field_cache"]["source_rows"] = args.source_rows
        if args.receiver_rows is not None:
            case["field_cache"]["receiver_rows"] = args.receiver_rows
        if args.solution_rows is not None:
            case["field_cache"]["solution_rows"] = args.solution_rows
        if args.launch:
            case["field_cache"]["launch"] = args.launch
    print(json.dumps(solve_cached(**case,checkpoint=state),allow_nan=False))

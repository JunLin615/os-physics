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


def solve(*, packet, source, drives, sheets, iterations, tolerance_V_m, tolerance_W,
          checkpoint=None, normal_flux=False, tile_rows=None, tile_budget=None, follow_pose=False, history_limit=None):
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
    moving_masks = any(s.get("masks") for s in sheets)
    if moving_masks and not follow_pose:
        raise ValueError("relative masks require follow_pose")
    poses = {s["station"]["pick"]["instance"]: dict(rotation=np.eye(3).tolist(),
             translation_m=[0.]*3) for s in sheets}
    completed = 0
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
        if state["incoming"] is not None:
            incoming = [_complex(v,(2,*g["shape"],4 if normal_flux else 2))
                        for v,g in zip(state["incoming"],grids,strict=True)]

    def pause():
        state = dict(job=key,tiles=cache,history=history,screens=screens,completed=completed,
                     incoming=None if incoming is None else [_pairs(x) for x in incoming])
        if moving_masks:
            state["poses"] = poses
        return dict(source=source,converged=False,history=history,partial_sweep=True,
                    checkpoint=dict(state=state,digest=_digest(state)))

    def illumination(target):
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
        incoming = [np.zeros((2,*g["shape"],4 if normal_flux else 2),complex) for g in grids]
        incoming[0][0] = launch

    for _ in range(iterations):
        next_fields = [np.zeros_like(x) for x in incoming]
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
            front_W,back_W = _watts(front,grid),_watts(back,grid)
            if min(front_W.min(),back_W.min())<0:
                raise ValueError("local reverse flux cannot drive a passive scalar absorber")
            watts = front_W+back_W
            # The probe with Ex=1 measures the complex reflected constant mode
            # including the area factor. Heat follows the two actual illuminations.
            probe = np.zeros_like(front)
            probe[...,0] = 1
            if i == len(screens):
                screens.append(pupil_train._screen(packet,source,_plane(probe,grid,wavelength),
                                                   watts,**station))
            hot = screens[i]
            screen = hot["screen"]
            phase = np.sqrt(screen["mode_fraction"])*np.exp(
                1j*np.asarray([[0 if v is None else v for v in row] for row in screen["phase_rad"]]))
            coverage = np.asarray(hot["audit"]["coverage"])
            plus,minus = _scatter(front,back,a,r,phase,coverage)
            forward_W,reverse_W = _watts(plus,grid),_watts(minus,grid)
            outgoing = forward_W+reverse_W
            audit = hot["audit"]
            losses.append((watts*a*coverage).tolist())
            results.append(dict(solution=hot["solution"],phase_rad=screen["phase_rad"],
                coverage=coverage.tolist(),absorbed_W=audit["absorbed_W"],
                thermal_mapping_error_W=audit["thermal_mapping_error_W"],
                back_W=float(_watts(back,grid).sum()),front_W=float(_watts(front,grid).sum()),
                blocked_W=audit["unreturned_W"],unresolved_modes_W=float(
                    (watts*(1-a)*coverage-outgoing).sum()),
                forward=_plane(plus,grid,wavelength),reverse=_plane(minus,grid,wavelength)))
            if normal_flux:
                results[i].update(forward_W=float(forward_W.sum()),reverse_W=float(reverse_W.sum()),
                                  front_pixel_W=front_W.tolist(),back_pixel_W=back_W.tolist())
            if follow_pose:
                selection = hot["solution"]["selection"]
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
        if follow_pose:
            light = illumination(targets[0])
            if light is None:
                return pause()
            launch,individual,power,drive_keys = light
        next_fields[0][0] = launch
        for i,grid in enumerate(targets):
            if i+1<len(sheets):
                wave = _tiles(cache,remaining,tile_rows,source,results[i]["forward"],grid["frame"],targets[i+1],normal=normal_flux)
                if wave is None:
                    return pause()
                next_fields[i+1][0] = wave
            if i:
                wave = _tiles(cache,remaining,tile_rows,source,results[i]["reverse"],grid["frame"],targets[i-1],True,normal_flux)
                if wave is None:
                    return pause()
                next_fields[i-1][1] = wave
        change = max(float(abs(x-y).max()) for x,y in zip(incoming,next_fields))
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
    if normal_flux:
        report["normal_flux"] = True
    if history_limit:
        report["completed"] = completed
    if not converged:
        state = dict(job=key,incoming=[_pairs(x) for x in incoming],history=history)
        if history_limit:
            state["completed"] = completed
        if tile_rows:
            state["tiles"] = cache
        if moving_masks:
            state["poses"] = poses
        report["checkpoint"] = dict(state=state,digest=_digest(state))
    return report


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    parser.add_argument("--resume",type=Path)
    args = parser.parse_args()
    state = project.loads(args.resume.read_text())["checkpoint"] if args.resume else None
    print(json.dumps(solve(**project.loads(args.job.read_text()),checkpoint=state),allow_nan=False))

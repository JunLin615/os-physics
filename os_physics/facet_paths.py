"""Nonsequential, power-normalized Jones rays on registered instrument faces."""
import argparse
from collections import defaultdict, deque
import json
from pathlib import Path

import numpy as np

from . import export, instrument, project, pupil_heat


def _vector(x):
    v = np.asarray(x,float)
    if v.shape!=(3,) or not np.isfinite(v).all():
        raise ValueError("give a finite Cartesian vector")
    return v


def _unit(x):
    v = _vector(x)
    size = np.linalg.norm(v)
    if not 0<size<np.inf:
        raise ValueError("need nonzero finite axis")
    return v/size


def _complex(pairs,shape):
    v = np.asarray(pairs,float)
    if v.shape!=(*shape,2) or not np.isfinite(v).all():
        raise ValueError("check complex component pairs")
    return v[...,0]+1j*v[...,1]


def _pairs(v):
    return np.stack([v.real,v.imag],axis=-1).tolist()


def _power(v):
    return float(np.vdot(v,v).real)


def _ports(model):
    matrix = _complex(model,(4,2))
    if np.linalg.norm(matrix,2)>1+1e-12:
        raise ValueError("passive Jones scattering required for all polarizations")
    return matrix


def _scatter(direction, field, normal, matrix):
    # s is shared by both output frames. At normal incidence use a
    # deterministic tangent for anisotropic coatings on either side.
    s = np.cross(direction,normal)
    if np.linalg.norm(s)<1e-12:
        s = np.cross(direction,np.eye(3)[np.argmin(abs(direction))])
    s = _unit(s)
    incoming = [s@field,np.cross(direction,s)@field]
    reflected = _unit(direction-2*(direction@normal)*normal)
    for mode,d,pair in zip(("R","T"),(reflected,direction),(matrix@incoming).reshape(2,2)):
        yield mode,d,pair[0]*s+pair[1]*np.cross(d,s)


def _probe_trace(point, direction, paths, clearance_m, intersect):
    """Compare object identities down selected geometric R/T prefixes."""
    pending = {"": (point, direction)}
    labels = []
    for path in paths:
        if path not in pending:
            continue
        x,d = pending[path]
        hit = intersect(x,d)
        labels.append((path,hit["id"] if hit else None))
        if hit:
            p = np.asarray(hit["mesh_point_mm"])*.001
            normal = _unit(hit["normal"])
            reflected = _unit(d-2*(d@normal)*normal)
            for mode,axis in (("R",reflected),("T",d)):
                pending[path+mode] = p+clearance_m*axis,axis
    return tuple(labels)


def _pass(*,packet,source,stations,rays,wavelength_m,max_hits,ray_budget,clearance_m,
          previous=None, bases=None, adaptive=None):
    """Thin two-sided sheets in vacuum. Deposit incoherent powers on P2 solids."""
    from os_render.scene import compile_scene
    from os_render.spatial import prepare,query

    if (not 0<wavelength_m<np.inf or not 0<clearance_m<np.inf or
            any(type(v)!=int or v<1 for v in (max_hits,ray_budget)) or not rays or len(rays)>ray_budget):
        raise ValueError("check wavelength, clearance and positive path budgets")
    build = bases is None
    if build:
        bases = []
    matrices = []
    seen = set()
    for station in stations:
        key = station["pick"]["instance"]
        if key in seen or "times_s" in station["thermal"] or "loads" in station["thermal"]:
            raise ValueError("use one steady selected face per independent instance")
        seen.add(key)
        matrices.append(_ports(station["jones"]))
        if build:
            bases.append(instrument.heated_facets(packet,**{k:station[k] for k in
                                                        ("pick","mesh","mechanical","thermal")}))
    state = bases if previous is None else previous
    record = export.render_assembly(packet,[b["selection"] for b in state],source=source,
                                    magnification=int(previous is not None))
    meshes = compile_scene(record["scene"],{})
    index,_ = prepare(None,meshes,{},lambda:None)
    objects = {o["id"]:i for i,o in enumerate(record["scene"]["objects"])}
    if adaptive:
        coherent,shadow = adaptive
        options = dict(shadow)
        routes = options.pop("paths",[])
        prefixes = {""}
        for path in routes:
            prefixes.update(path[:i] for i in range(1,len(path)+1))
        paths = sorted(prefixes,key=lambda p:(len(p),p))
        queries = 0
        def intersect(point,direction):
            nonlocal queries
            queries += 1
            request = dict(origin=(1000*point).tolist(),direction=direction.tolist())
            hits = query(meshes,index,[request],1,lambda:None)[0]["hits"]
            return hits[0] if hits else None

        def first(point,direction):
            if routes:
                return _probe_trace(point,direction,paths,clearance_m,intersect)
            hit = intersect(point,direction)
            return hit["id"] if hit else None

        rays,overlay = coherent_launch(**coherent,wavelength_m=wavelength_m,ray_budget=ray_budget,
                                       first_hit=first,**options)
        if routes:
            overlay["shadow"].update(paths=paths,queries=queries)
    pending = deque()
    launched = 0.
    for i,ray in enumerate(rays):
        d = _unit(ray["direction"])
        e = _complex(ray["field_sqrt_W"],(3,))
        if not 0<_power(e)<np.inf or abs(d@e)>1e-12*np.linalg.norm(e):
            raise ValueError("use nonzero transverse power amplitudes")
        pending.append((str(i),_vector(ray["origin_m"]),d,e,0))
        launched += _power(e)
    visits = []
    leaves = []
    loads = [defaultdict(list) for _ in stations]
    escaped = truncated = absorbed = 0.
    cut = defaultdict(float)
    used = 0
    while pending:
        path,x,d,e,depth = pending.popleft()
        power = _power(e)
        limited = depth>=max_hits or used>=ray_budget
        if not limited:
            used += 1
            start = x+clearance_m*d if depth else x
            request = dict(origin=(start*1000).tolist(),direction=d.tolist())
            hits = query(meshes,index,[request],1,lambda:None)[0]["hits"]
        if limited or not hits:
            leaves.append(dict(path=path,origin_m=x.tolist(),direction=d.tolist(),
                               field_sqrt_W=_pairs(e),power_W=power,limited=limited))
            if limited:
                truncated += power
                cut[depth,"hits" if depth>=max_hits else "queries"] += power
            else:
                escaped += power
            continue
        hit = hits[0]
        i = objects[hit["id"]]
        triangle = hit["triangle"]
        point = np.asarray(hit["mesh_point_mm"])*.001
        distance = float((point-x)@d)
        if distance<=0:
            raise ValueError("launch away from a surface")
        field = e*np.exp(2j*np.pi*(distance%wavelength_m)/wavelength_m)
        matrix = matrices[i]
        obs = state[i]["selection"]["observation"]
        ids = np.asarray(obs["nodes"])[obs["triangles"][triangle]]
        temperature = pupil_heat.mean_temperature(state[i]["thermal"],[ids],
            [(0,0,0,[*hit["weights"],1.])],(1,1))[0][0]
        if "hot_jones" in stations[i]:
            law = stations[i]["hot_jones"]
            low,high = law["range_K"]
            if not 0<low<high<np.inf:
                raise ValueError("need increasing positive coating temperatures")
            f = np.clip((temperature-low)/(high-low),0.,1.)
            matrix = (1-f)*matrix+f*_ports(law["jones"])
        branches = list(_scatter(d,field,_unit(hit["normal"]),matrix))
        heat = max(0.,power-sum(_power(v) for _,_,v in branches))
        absorbed += heat
        if heat:
            loads[i][triangle].append([*hit["weights"],heat])
        visits.append(dict(path=path,instance=stations[i]["pick"]["instance"],
                           triangle=triangle,temperature_K=temperature,point_m=point.tolist(),distance_m=distance,
                           incident_W=power,absorbed_W=heat,
                           outgoing_W={k:_power(v) for k,_,v in branches}))
        for mode,axis,v in branches:
            if _power(v)>0:
                pending.append((path+mode,point,axis,v,depth+1))

    solutions = {}
    for station,base,samples in zip(stations,bases,loads):
        obs = base["selection"]["observation"]
        faces = np.asarray(obs["nodes"])[obs["triangles"]]
        flux = [dict(faces=[faces[i].tolist()],samples_W=rows) for i,rows in samples.items()]
        thermal = station["thermal"]
        hot = instrument.heated_facets(packet,station["pick"],mesh=station["mesh"],
            mechanical=station["mechanical"],thermal=dict(thermal,fluxes=[*thermal.get("fluxes",[]),*flux]))
        extra = hot["thermal"]["input_W"]-base["thermal"]["input_W"]
        hot["mapping_error_W"] = extra-sum(r[3] for rows in samples.values() for r in rows)
        solutions[station["pick"]["instance"]] = hot
    detail = dict(truncation=[dict(depth=k,reason=r,power_W=w) for (k,r),w in sorted(cut.items())])
    if adaptive:
        detail["overlay"] = overlay
    return bases,dict(**detail,source=source,visits=visits,leaves=leaves,solutions=solutions,
                launched_W=launched,absorbed_W=absorbed,escaped_W=escaped,truncated_W=truncated,
                balance_W=launched-absorbed-escaped-truncated,queries=used)



def _bundle(grid, wavelength):
    """Periodic paraxial propagation of power amplitudes in a transverse frame."""
    u,v = map(_unit,grid["axes"])
    if abs(u@v)>1e-12:
        raise ValueError("orthogonal source axes required")
    d = _unit(np.cross(u,v))
    dx,dy = grid["pitch_m"]
    gap = grid["gap_m"]
    if not (0<dx<np.inf and 0<dy<np.inf and 0<=gap<np.inf and 0<wavelength<np.inf):
        raise ValueError("check pitch, wavelength and gap")
    field = np.asarray(grid["xy_sqrt_W"],float)
    if field.ndim!=4 or min(field.shape)<1:
        raise ValueError("give rows of transverse amplitude pairs")
    ny,nx = field.shape[:2]
    a = _complex(field,(ny,nx,2))
    fx,fy = np.fft.fftfreq(nx,dx),np.fft.fftfreq(ny,dy)
    phase = 2*np.pi*((gap%wavelength)/wavelength)-np.pi*wavelength*gap*(fx**2+fy[:,None]**2)
    b = np.fft.ifft2(np.fft.fft2(a,axes=(0,1))*np.exp(1j*phase[...,None]),axes=(0,1))
    center = _vector(grid["center_m"])+gap*d
    rays = []
    for y,x in np.ndindex(ny,nx):
        e = b[y,x]@np.array([u,v])
        if _power(e)>0:
            point = center+(x-(nx-1)/2)*dx*u+(y-(ny-1)/2)*dy*v
            rays.append(dict(origin_m=point.tolist(),direction=d.tolist(),field_sqrt_W=_pairs(e)))
    return rays,dict(input_W=_power(a),output_W=_power(b),xy_sqrt_W=_pairs(b))


def _receiver(leaves, plane, wavelength):
    """Forward escaping branches, one constant transverse mode per detector bin."""
    center = _vector(plane["center_m"])
    u,v = map(_unit,plane["axes"])
    n = _unit(np.cross(u,v))
    nx,ny = plane["shape"]
    dx,dy = plane["pitch_m"]
    if (abs(u@v)>1e-12 or any(type(k)!=int or k<1 for k in (nx,ny))
            or not (0<dx<np.inf and 0<dy<np.inf)):
        raise ValueError("check receiver axes, shape and pitch")
    field = np.zeros((ny,nx,2),complex)
    intensity = np.zeros((ny,nx))
    moments = np.zeros(2)
    for ray in leaves:
        d = np.asarray(ray["direction"])
        if ray["limited"] or n@d<=0:
            continue
        r = np.asarray(ray["origin_m"])-center
        distance = -(r@n)/(d@n)
        if distance<0:
            continue
        xy = np.array([u,v])@(r+distance*d)
        x,y = np.floor(xy/[dx,dy]+np.array([nx,ny])/2).astype(int)
        if 0<=x<nx and 0<=y<ny:
            e = np.array([u,v])@_complex(ray["field_sqrt_W"],(3,))
            field[y,x] += e*np.exp(2j*np.pi*((distance%wavelength)/wavelength))
            intensity[y,x] += _power(e)
            moments += xy*_power(e)
    return dict(incoherent_W=float(intensity.sum()),incoherent_pixels_W=intensity.tolist(),
                centroid_m=(moments/intensity.sum()).tolist() if intensity.sum() else None,
                coherent_proxy_W=_power(field),xy_sqrt_W=_pairs(field))



def wave_rays(wave, center_m, axes):
    """Flux-match a forward vector plane to parallel rays preserving Jones ratios."""
    plane = wave["plane"]
    flux = np.asarray(wave["flux_z_W_m2"],float)
    u,v = map(_unit,axes)
    center = _vector(center_m)
    dx,dy = np.array([plane["dx_nm"],plane["dy_nm"]])*1e-9
    if (flux.ndim!=2 or not np.isfinite(flux).all() or np.any(flux<0)
            or abs(u@v)>1e-12 or plane.get("n",1)!=1 or not 0<dx<np.inf or not 0<dy<np.inf):
        raise ValueError("need forward vacuum flux and orthogonal launch axes")
    d = _unit(np.cross(u,v))
    ex,ey = (_complex(plane[k],flux.shape) for k in ("ex","ey"))
    ny,nx = flux.shape
    rays = []
    for y,x in np.ndindex(flux.shape):
        if flux[y,x]>0:
            e = ex[y,x]*u+ey[y,x]*v
            if not 0<_power(e)<np.inf:
                raise ValueError("missing transverse polarization at positive flux")
            e *= np.sqrt(flux[y,x]*dx*dy/_power(e))
            point = center+(x-(nx-1)/2)*dx*u+(y-(ny-1)/2)*dy*v
            rays.append(dict(origin_m=point.tolist(),direction=d.tolist(),field_sqrt_W=_pairs(e)))
    return rays

def coherent_launch(branches, center_m, axes, order, wavelength_m, ray_budget, *,
                    first_hit=None, levels=0, probe_budget=0, min_levels=0):
    """Overlay piecewise constant E,H cells on a common vacuum plane.

    Offsets are physical transverse centre displacements, independent of the
    upstream simulation origin. Each subrectangle has one local energy direction.
    """
    u,v = map(_unit,axes)
    frame = np.array([u,v,np.cross(u,v)])
    center = _vector(center_m)
    if (abs(u@v)>1e-12 or type(order)!=int or order<1 or not branches
            or type(ray_budget)!=int or ray_budget<order**2):
        raise ValueError("check orthogonal axes, branches and quadrature budget")
    nodes,weights = np.polynomial.legendre.leggauss(order)
    grids = []
    separate = []
    for branch in branches:
        wave = branch["wave"]
        plane = wave["plane"]
        unit = plane["field_unit_v_m"]
        phase = branch.get("phase_rad",0.)
        pitch = np.array([plane["dx_nm"],plane["dy_nm"]],float)*1e-9
        offset = np.asarray(branch["offset_m"],float)
        if (offset.shape!=(2,) or not np.isfinite(offset).all() or not np.isfinite(phase)
                or plane.get("n",1)!=1 or not 0<unit<np.inf or pitch.shape!=(2,)
                or not np.isfinite(pitch).all() or min(pitch)<=0
                or not np.isclose(plane["wavelength_nm"]*1e-9,wavelength_m,rtol=1e-12,atol=0)):
            raise ValueError("check vacuum wavelength, phase, registration and field units")
        flux = np.asarray(wave["flux_z_W_m2"],float)
        if flux.ndim!=2 or not flux.size or not np.isfinite(flux).all():
            raise ValueError("give a finite rectangular wave")
        def component(a):
            return _complex(a,flux.shape)*np.exp(1j*phase)
        e = np.stack([unit*component(plane["ex"]),unit*component(plane["ey"]),
                      component(wave["ez_V_m"])],axis=-1)
        h = np.stack([component(wave["H_A_m"][k]) for k in "xyz"],axis=-1)
        computed = .5*np.cross(e,h.conj()).real[...,2]
        if not np.allclose(computed,flux,rtol=1e-10,atol=0):
            raise ValueError("electric and magnetic fields disagree with flux")
        separate.append(float(computed.sum()*pitch.prod()))
        x,y = [o+(np.arange(n+1)-n/2)*p for o,p,n in zip(offset,pitch,flux.shape[::-1])]
        if any(np.any(np.diff(a)<=0) for a in (x,y)):
            raise ValueError("unresolved plane coordinates")
        grids.append((x,y,e,h))

    rays = []
    total = 0.
    cells = 0
    if any(type(x)!=int or x<0 for x in (levels,probe_budget)) or (levels and first_hit is None):
        raise ValueError("check shadow levels, probe budget and first-hit callback")
    if type(min_levels)!=int or not 0<=min_levels<=levels:
        raise ValueError("require 0 <= min_levels <= levels")
    probes = splits = 0
    mixed = unchecked = 0.

    def panels(x0,x1,y0,y1,direction,power,depth):
        nonlocal probes,splits,mixed,unchecked
        if not levels:
            yield x0,x1,y0,y1,power
            return
        xm,ym = (x0+x1)/2,(y0+y1)/2
        if probes+5>probe_budget:
            unchecked += power
        else:
            labels = {first_hit(center+x*u+y*v,direction) for x,y in
                      ((x0,y0),(x1,y0),(x0,y1),(x1,y1),(xm,ym))}
            probes += 5
            if len(labels)>1 or depth<min_levels:
                if depth<levels and x0<xm<x1 and y0<ym<y1:
                    splits += 1
                    for l,r in ((x0,xm),(xm,x1)):
                        for b,t in ((y0,ym),(ym,y1)):
                            yield from panels(l,r,b,t,direction,power/4,depth+1)
                    return
                mixed += power
        yield x0,x1,y0,y1,power

    edges = np.unique(np.concatenate([g[1] for g in grids]))
    for bottom,top in zip(edges,edges[1:]):
        active = [(x,e[j],h[j]) for x,y,e,h in grids
                  if y[0]<=bottom<y[-1] for j in [np.searchsorted(y,bottom,side="right")-1]]
        if not active:
            continue
        cuts = np.unique(np.concatenate([g[0] for g in active]))
        for left,right in zip(cuts,cuts[1:]):
            E,H = np.zeros((2,3),complex)
            for x,e,h in active:
                if x[0]<=left<x[-1]:
                    i = np.searchsorted(x,left,side="right")-1
                    E += e[i]
                    H += h[i]
            flow = .5*np.cross(E,H.conj()).real
            if not np.isfinite(flow).all() or flow[2]<0:
                raise ValueError("cannot represent reverse or invalid local flux")
            if flow[2]==0:
                continue
            d = _unit(flow)
            polarization = (E-d*(d@E))@frame
            if not 0<_power(polarization)<np.inf:
                raise ValueError("need transverse electric field")
            polarization /= np.sqrt(_power(polarization))
            power = flow[2]*(right-left)*(top-bottom)
            total += power
            cells += 1
            for l,r,b,t,w in panels(left,right,bottom,top,d@frame,power,0):
                if len(rays)+order**2>ray_budget:
                    raise ValueError("increase ray budget for the illuminated overlay")
                for j,i in np.ndindex(order,order):
                    x = l+(1+nodes[i])*(r-l)/2
                    y = b+(1+nodes[j])*(t-b)/2
                    field = polarization*np.sqrt(w*weights[i]*weights[j]/4)
                    rays.append(dict(origin_m=(center+x*u+y*v).tolist(),direction=(d@frame).tolist(),
                                     field_sqrt_W=_pairs(field)))
    audit = {}
    if levels:
        audit["shadow"] = dict(probes=probes,splits=splits,mixed_W=float(mixed),
                               unchecked_W=float(unchecked))
    return rays,dict(**audit,branch_W=separate,interference_W=float(total-sum(separate)),
                     combined_W=float(total),lit_cells=cells,samples=len(rays))


def solve(*,packet,source,stations,wavelength_m,max_hits,ray_budget,clearance_m,
          rays=None,bundle=None,feedback=None,receivers=None,incident_wave=None,coherent=None,shadow=None):
    """Retrace a fixed launch on true-scale displacements after each steady solve."""
    if sum(x is not None for x in (rays,bundle,incident_wave,coherent))!=1:
        raise ValueError("choose one launch source")
    if shadow is not None and (not coherent or not shadow.get("levels") or not {"levels","probe_budget"}<=set(shadow)
            or set(shadow)-{"levels","probe_budget","paths","min_levels"}):
        raise ValueError("shadow requires coherent launch, levels and probe_budget")
    if shadow:
        routes = shadow.get("paths",[])
        if (not isinstance(routes,list) or type(max_hits)!=int or
                any(not isinstance(p,str) or not 0<len(p)<max_hits or set(p)-set("RT")
                    for p in routes)):
            raise ValueError("shadow paths need R/T strings shorter than max_hits")
    if coherent is not None:
        rays,overlay = coherent_launch(**coherent,wavelength_m=wavelength_m,ray_budget=ray_budget)
        if not rays:
            raise ValueError("zero forward illumination after superposition")
    if incident_wave is not None:
        if not np.isclose(incident_wave["wave"]["plane"]["wavelength_nm"]*1e-9,
                          wavelength_m,rtol=1e-12,atol=0):
            raise ValueError("match the incident wavelength")
        rays = wave_rays(**incident_wave)
    if bundle is not None:
        rays,gap = _bundle(bundle,wavelength_m)
    limit = 1
    if feedback is not None:
        limit = feedback["iterations"]
        tol = feedback["tolerance_m"]
        ktol = feedback["tolerance_K"]
        if type(limit)!=int or limit<2 or not (0<tol<np.inf and 0<ktol<np.inf):
            raise ValueError("check iteration count and displacement and thermal tolerances")
    previous = bases = None
    history = []
    for _ in range(limit):
        bases,result = _pass(packet=packet,source=source,stations=stations,rays=rays,
            wavelength_m=wavelength_m,max_hits=max_hits,ray_budget=ray_budget,
            clearance_m=clearance_m,previous=previous,bases=bases,
            adaptive=(coherent,shadow) if shadow else None)
        current = list(result["solutions"].values())
        row = dict(absorbed_W=result["absorbed_W"],truncated_W=result["truncated_W"],
                   receivers={k:_receiver(result["leaves"],p,wavelength_m)
                              for k,p in (receivers or {}).items()})
        if shadow:
            row["shadow"] = result["overlay"]["shadow"]
        history.append(row)
        if previous is not None:
            du = max(float(np.linalg.norm(np.subtract(a["solid"]["displacement_m"],
                b["solid"]["displacement_m"]),axis=1).max()) for a,b in zip(current,previous))
            dt = max(float(abs(np.subtract(a["thermal"][k],b["thermal"][k])).max())
                     for a,b in zip(current,previous) for k in ("temperature_K","mid_temperature_K"))
            row.update(change_m=du,change_K=dt)
            if du<=tol and dt<=ktol:
                break
        previous = current
    if feedback is not None:
        result["feedback"] = dict(converged=du<=tol and dt<=ktol,history=history)
    if receivers:
        result["receivers"] = row["receivers"]
    if bundle is not None:
        result["gap"] = gap
    if coherent is not None and not shadow:
        result["overlay"] = overlay
    return result

def refine(job, *, levels, truncated_W, change_W, change_m, change_K):
    """Compare re-solved overlays at increasing launch orders and path budgets."""
    if (not job.get("coherent") or not job.get("feedback") or len(levels)<2 or
            any(not 0<=x<np.inf for x in (truncated_W,change_W,change_m,change_K))):
        raise ValueError("need coherent feedback, multiple budgets and finite nonnegative limits")
    last = (0,0,0)
    for level in levels:
        current = tuple(level[k] for k in ("order","max_hits","ray_budget"))
        if (any(type(x)!=int or x<y for x,y in zip(current,last)) or
                current[0]<=last[0] or min(current)<1):
            raise ValueError("increase quadrature order and preserve or raise both path budgets")
        last = current

    history = []
    previous = None
    for level in levels:
        request = dict(job,coherent=dict(job["coherent"],order=level["order"]),
                       max_hits=level["max_hits"],ray_budget=level["ray_budget"])
        result = solve(**request)
        shadow_audit = result.get("overlay",{}).get("shadow",{})
        resolved = not shadow_audit.get("unchecked_W") and result["feedback"]["converged"] and result["truncated_W"]<=truncated_W
        row = dict(truncation=result.get("truncation",[]),shadow=shadow_audit,order=level["order"],max_hits=level["max_hits"],ray_budget=level["ray_budget"],
                   absorbed_W=result["absorbed_W"],truncated_W=result["truncated_W"],
                   queries=result["queries"],thermal_converged=result["feedback"]["converged"],
                   eligible=resolved)
        accepted = False
        if previous is not None:
            watts = sum(abs(result[k]-previous[k]) for k in ("absorbed_W","escaped_W","truncated_W"))
            displacement = temperature = 0.
            for key,part in result["solutions"].items():
                old = previous["solutions"][key]
                watts += abs(part["thermal"]["input_W"]-old["thermal"]["input_W"])
                displacement = max(displacement,float(np.linalg.norm(np.subtract(
                    part["solid"]["displacement_m"],old["solid"]["displacement_m"]),axis=1).max()))
                for name in ("temperature_K","mid_temperature_K"):
                    temperature = max(temperature,float(abs(np.subtract(
                        part["thermal"][name],old["thermal"][name])).max()))
            visible = True
            for key,plane in result.get("receivers",{}).items():
                old = previous["receivers"][key]
                watts += float(abs(np.subtract(plane["incoherent_pixels_W"],
                                               old["incoherent_pixels_W"])).sum())
                if plane["centroid_m"] is None or old["centroid_m"] is None:
                    visible = False
                else:
                    displacement = max(displacement,float(np.linalg.norm(np.subtract(
                        plane["centroid_m"],old["centroid_m"]))))
            row.update(change_W=watts,change_m=displacement,change_K=temperature,visible=visible)
            accepted = (history[-1]["eligible"] and resolved and visible and
                        watts<=change_W and displacement<=change_m and temperature<=change_K)
        history.append(row)
        if accepted:
            break
        previous = result
    result["refinement"] = dict(converged=accepted,history=history)
    return result


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    job = project.loads(parser.parse_args().job.read_text())
    options = job.pop("refinement",None)
    result = solve(**job) if options is None else refine(job,**options)
    print(json.dumps(result,allow_nan=False))

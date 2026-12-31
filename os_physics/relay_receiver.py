"""Strip-wise visible receiver quadrature for cached coherent thermal relays."""
from itertools import combinations

import numpy as np

from . import export, instrument, pupil_heat, relay_blocks
from .thermal_relay import _plane, _watts, mask_triangles


def accumulate(totals, loads):
    """Integrate all six P2 face functions. Vertex weights can be negative."""
    for load in loads:
        face = tuple(load["faces"][0])
        rows = np.asarray(load["samples_W"])
        b = rows[:,:3]
        if (not np.isfinite(rows).all() or b.min() < -1e-10
                or abs(b.sum(axis=1)-1).max() > 1e-10):
            raise ValueError("invalid receiver quadrature")
        basis = np.column_stack([b*(2*b-1),*(4*b[:,i]*b[:,j] for i,j in combinations(range(3),2))])
        totals.setdefault(face,np.zeros(6))[:] += rows[:,3] @ basis


def equivalent(totals):
    """The six nodal positions are dual to the quadratic shape functions."""
    eye = np.eye(3)
    nodes = np.vstack([eye,*[(a+b)/2 for a,b in combinations(eye,2)]])
    return [dict(faces=[list(face)],samples_W=np.column_stack((nodes,w)).tolist())
            for face,w in totals.items()]


def delta(root, old, new, rows):
    left,right = (relay_blocks.load(root,key,1) for key in (old,new))
    if left.shape != right.shape:
        raise ValueError("heat history changed shape")
    return sum(float(abs(left[i:i+rows]-right[i:i+rows]).sum()) for i in range(0,len(left),rows))


def receive(root, rows, packet, source, spec, station, poses, waves, wavelength, archive=None):
    from os_render.scene import compile_scene
    from os_render.spatial import prepare, query

    grid = spec["grid"]
    shape = grid["shape"]
    a,r = station["absorptance"],spec["reflectance"]
    mesh,thermal = station["mesh"],station["thermal"]
    pick = station["pick"]
    clearance = station["ray_clearance_m"]
    if (not station.get("finite") or "times_s" in thermal or "loads" in thermal
            or not 0<clearance<np.inf):
        raise ValueError("use finite steady pupils and positive ray clearance")
    origin = np.asarray(station["origin_m"])
    axes = np.array([station["u"],station["v"]])
    axis = np.cross(*axes)
    pitch = np.array([grid["dx_nm"],grid["dy_nm"]])*1e-9
    masks = spec.get("directional_masks")
    if masks and ("blockers_m" in station or set(masks)-{"front","back"}):
        raise ValueError("give front/back masks without material blockers")
    sides = ([mask_triangles(masks.get(k,[]),pick["instance"],poses) for k in ("front","back")]
             if masks else [station.get("blockers_m",[])])
    depth = spec.get("rear_depth_m")
    if "rear_depth_m" in spec:
        if not isinstance(depth,(float,int)) or isinstance(depth,bool) or not 0<depth<np.inf:
            raise ValueError("give a positive rear_depth_m")
        if not masks:
            sides *= 2
    # Keep pixel identity in the forward material chart. Reverse local v
    # on the far skin so its chart normal points towards the rear source.
    charts = [(origin,axes,axis)]
    if depth:
        charts.append((origin-axis*depth+axes[1]*(shape[0]-1)*pitch[1],
                       np.array([axes[0],-axes[1]]),-axis))
    else:
        charts.append(charts[0])
    opaque = []
    for name in station.get("opaque_instances",()):
        item, = [obj for obj in packet["instances"] if obj["id"]==name]
        opaque.extend(np.asarray(item["vertices_mm"])[item["triangles"]]/1000)
    blockers = [list(side)+opaque for side in sides]
    model = dict(mesh=mesh,thermal=thermal,mechanical=station["mechanical"])
    def solve():
        if archive is None:
            return None,instrument.heated_facets(packet,pick,**model)
        from . import relay_archive as db
        def compute():
            return db.pack(root,instrument.heated_facets(packet,pick,**model),archive["size"])
        key,manifest = db.cached(root,["elastic",archive,packet,pick,model],compute)
        db.verify(root,manifest)
        fields = ["input_W"]
        if "thermal_split" in model:
            fields.extend(["temperature_K","mid_edges","mid_temperature_K"])
            if "matched_bulk" in spec:
                fields.append("structural_mean_K")
        return key,db.restore(root,dict(selection=manifest["selection"],
            max_vertex_error_m=manifest["max_vertex_error_m"],
            thermal={k:manifest["thermal"][k] for k in fields}))

    _,base = solve()
    obs = base["selection"]["observation"]
    faces = np.asarray(obs["nodes"])[obs["triangles"]]
    triangles = np.asarray(mesh["nodes_m"])[faces]
    cold = export.render_registered(packet,source=source,magnification=0,**base["selection"])
    meshes = compile_scene(cold["scene"],{})
    index,_ = prepare(None,meshes,{},lambda:None)

    base_input = base["thermal"]["input_W"]
    del base

    def strips():
        for i in range(0,shape[0],rows):
            yield slice(i,min(i+rows,shape[0]))

    def project(sl, side, data, *, fine=False, probes=None, loads=False):
        xyz,f = (refined,skin) if fine else (mesh,faces)
        start,basis,_ = charts[side]
        flip = bool(depth and side)
        values = data[::-1] if flip else data
        first = shape[0]-sl.stop if flip else sl.start
        flux,power,area = pupil_heat.deposit(xyz["nodes_m"],f,start,basis,pitch,values,clearance,
            blockers[side],probes=probes,row_start=first,loads_needed=loads)
        if flip and probes is not None:
            probes[:] = [(len(data)-1-y,x,i,w) for y,x,i,w in probes]
        return flux,power,area[::-1] if flip else area

    rounds = station.get("thermal_rounds",0)
    marked = set()
    if rounds:
        for sl in strips():
            for k in range(len(sides)):
                _,lit,_ = project(sl,k,np.ones((sl.stop-sl.start,shape[1])))
                marked.update(np.flatnonzero(lit))
    refined,fields,parents,children = pupil_heat.refine(mesh,thermal,faces,marked,rounds)
    skin = [f for _,f in children]
    totals = {}
    absorbed = np.zeros(2)
    blocked = np.zeros(2)
    incident = np.zeros(2)

    def inputs(sl,k):
        watts = _watts(waves[k][sl],grid)
        if watts.min()<0:
            raise ValueError("local reverse flux cannot drive a passive scalar absorber")
        return watts

    def heat():
        for sl in strips():
            loss = np.zeros((sl.stop-sl.start,shape[1]))
            for k in range(2):
                watts = inputs(sl,k)
                loads,power,coverage = project(sl,k if len(sides)==2 else 0,watts*a,fine=True,loads=True)
                accumulate(totals,loads)
                incident[k] += watts.sum()
                absorbed[k] += power.sum()
                blocked[k] += (watts*(1-coverage)).sum()
                loss += watts*a*coverage
            yield loss[...,None]

    heat_key = relay_blocks.store(root,shape,heat(),1)
    model.update(thermal_split=(refined,parents),
                 thermal=dict(fields,fluxes=[*fields.get("fluxes",[]),*equivalent(totals)]))
    solution_key,solution = solve()
    hot = export.render_registered(packet,source=source,magnification=0,**solution["selection"])

    if archive:
        from . import relay_archive as db
        chart_key = db.digest(["probe",archive,packet,source,pick,solution_key,grid,station,
                               blockers,depth,wavelength])

    def sample(sl,k,watts):
        reference,basis,normal = charts[k]
        probes = []
        _,_,area = project(sl,k,watts,probes=probes)
        rays = []
        for _,_,i,b in probes:
            p = b[:3] @ triangles[i]
            start = p+normal*((reference-p)@normal+clearance)
            rays.append(dict(origin=(1000*start).tolist(),direction=(-normal).tolist()))
        found = query(meshes,index,rays,1,lambda:None) if rays else []
        hits = [row["hits"][0] for row in found if row["hits"]]
        if len(hits)!=len(rays):
            raise ValueError("incomplete receiver quadrature ray coverage")
        unit = _plane(np.broadcast_to([1+0j,0j],(*watts.shape,2)),grid,wavelength)
        result = pupil_heat.coherent(hot,unit,probes,hits,basis,watts.shape)
        probes = []
        _,_,coverage = project(sl,k,watts,fine=True,probes=probes)
        if abs(coverage-area).max()>1e-8 or coverage.max()>1+1e-8:
            raise ValueError("unresolved projected coverage")
        temp = pupil_heat.mean_temperature(solution["thermal"],skin,probes,watts.shape)
        data = np.empty((*watts.shape,5))
        data[...,0] = watts
        data[...,1] = coverage
        data[...,2:4] = result["plane"]["ex"]
        data[...,4] = np.where(coverage>0,np.asarray(temp,float),0)
        return data

    def screen(k):
        for sl in strips():
            watts = inputs(sl,k)
            if len(sides)==1:
                watts += inputs(sl,1)
            if not archive:
                yield sample(sl,k,watts)
                continue
            def compute():
                return relay_blocks.store(root,watts.shape,[sample(sl,k,watts)],5)
            _,ref = db.cached(root,[chart_key,k,sl.start,sl.stop,watts.tolist()],compute)
            yield relay_blocks.load(root,ref,5)

    keys = [relay_blocks.store(root,shape,screen(k),5) for k in range(len(sides))]
    maps = [relay_blocks.load(root,key,5) for key in keys]

    class Phase:
        def __init__(self, data, sign=1):
            self.data = data
            self.sign = sign

        def __getitem__(self, sl):
            return self.data[sl,:,2]+self.sign*1j*self.data[sl,:,3]

    forward,reverse,powers = relay_blocks.scatter(root,rows,*waves,a,r,Phase(maps[0]),
        maps[0][...,1],Phase(maps[1],-1 if depth else 1) if len(maps)==2 else None,maps[-1][...,1],grid,wavelength)
    error = float(solution["thermal"]["input_W"]-base_input-absorbed.sum())
    report = dict(solution=solution,receiver_keys=keys,absorbed_W=float(absorbed.sum()),
        thermal_mapping_error_W=error,front_W=float(incident[0]),back_W=float(incident[1]),
        blocked_W=float(blocked.sum()),forward=forward,reverse=reverse,
        forward_W=float(powers[0]),reverse_W=float(powers[1]),
        unresolved_modes_W=float((incident-blocked).sum()*(1-a)-powers.sum()))
    if archive:
        report["solution_key"] = solution_key
        report["solution"] = dict(selection=solution["selection"],
                                  max_vertex_error_m=solution["max_vertex_error_m"])
    if "matched_bulk" in spec:
        from . import relay_bulk
        report["matched_bulk"] = relay_bulk.index(spec["matched_bulk"],mesh,
                                                 solution["thermal"]["structural_mean_K"],thermal["reference_K"])
    if depth:
        report["rear_chart"] = dict(origin_m=charts[1][0].tolist(),u=axes[0].tolist(),
            v=(-axes[1]).tolist(),reverse_rows=True,depth_m=depth)
    if len(sides)==2:
        report.update(directional_triangles_m=sides,front_absorbed_W=float(absorbed[0]),
            back_absorbed_W=float(absorbed[1]),front_blocked_W=float(blocked[0]),
            back_blocked_W=float(blocked[1]),back_mapping_error_W=error)
    return report,heat_key

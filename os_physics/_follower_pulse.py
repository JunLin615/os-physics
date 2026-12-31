"""Export a follower equilibrium with fixed or renewable material projections."""
import numpy as np
from scipy.sparse import csr_matrix

from .frame import _array, _indices
from .overlap import TRIANGLE_RULE


def export(parts, bodies, pairs, row, step, frame, *, rho_kg_m3, segments,
           viscous_s=None, observations=None, sparse_modes=None, search=False, hold_fixed=False,
           capacity_law=None, conductivity_law=None, reentry=False, current_area=False):
    from .follower_solid import _release
    from .import_contact import _step

    if type(search) is not bool:
        raise ValueError("use boolean follower search")
    if (type(reentry) is not bool or type(current_area) is not bool
            or (reentry or current_area) and not search):
        raise ValueError("use boolean reentry and current_area with follower search")
    if not segments:
        raise ValueError("supply a nonempty pulse schedule")
    if set(rho_kg_m3) != set(parts) or set(viscous_s or {})-set(parts):
        raise ValueError("give density for every body and optional viscosity by body")
    nodes, cells, materials, ids, fixed = [], [], [], [], []
    temperature, offset, stress, surfaces, skins = [], [], [], {}, {}
    for name, p in parts.items():
        local = _release(parts, bodies, row, step, frame, body=name, segments=[],
                         rho_kg_m3=rho_kg_m3[name], viscous_s=(viscous_s or {}).get(name, 0.))
        body = local["structure"]
        start = p["start"]
        nodes.extend(body["nodes_m"])
        cells.extend((start+p["cells"]).tolist())
        fixed.extend((3*start+np.asarray(body["fixed"], int)).tolist())
        ids.extend([len(materials)]*len(p["cells"]))
        materials.extend(body["materials"])
        temperature.extend(local["thermal"]["initial_K"])
        offset.extend(local["initial"]["relative_m"])
        fields = row["bodies"][name]
        sigma = np.array(fields["stress_Pa"])[:, [[0,3,5],[3,1,4],[5,4,2]]]
        rotated = p["R"] @ sigma @ p["R"].T
        stress.extend(rotated[:, [0,1,2,0,1,2], [0,1,2,1,2,0]].tolist())
        skins[name] = p["triangles"]+start
        for face, tris in p["data"]["faces"].items():
            surfaces[name, face] = (start+np.asarray(tris)).tolist()

    structure = dict(nodes_m=nodes, tetrahedra=cells, frame=frame, fixed=fixed,
                     materials=materials, material_ids=ids)
    x = np.asarray(nodes)
    samples, gap, pressure, shear = [], [], [], []
    lookup = {(law["source"], law["target"]): i for i, law in enumerate(pairs)}
    for site in row["contact"]["samples"]:
        a, b = site["source"], site["target"]
        if b is None and not search:
            raise ValueError("coupled pulse needs every source site mapped at handoff")
        # An unmapped point keeps its source lane. It has no target stencil.
        option = b or site.get("assigned_target") or next(k for src,k in lookup if src==a)
        index = lookup[a,option]
        left = skins[a][site["face"]]
        right = skins[b][site["target_face"]] if b else np.empty(0,int)
        w = TRIANGLE_RULE[site["quadrature"]%3]
        area = site["area_m2"]
        samples.append(dict(pair=index, nodes=np.r_[left,right].tolist(), area_m2=area,
                            source_shape=w.tolist(), target_shape=site.get("target_shape")))
        gap.append(site.get("gap_m",0.))
        pressure.append(site.get("pressure_Pa",0.))
        shear.append((np.asarray(site.get("tangential_N", [0.,0.,0.]))/area).tolist())

    preload = dict(patches=[], foundations=[], joints=[], ties=[], shortening_m=[],
                   displacement_m=offset, stress_Pa=stress, time_s=row["time_s"],
                   effective_gap_m=gap, pressure_Pa=pressure, shear_Pa=shear,
                   projection=dict(samples=samples, pairs=pairs))
    if search:
        preload["projection"]["skins"] = {k:v.tolist() for k,v in skins.items()}
        for sample, site in zip(samples, row["contact"]["samples"]):
            sample.update(face=site["face"], target_face=site.get("target_face"))
    drives = []
    for segment in segments:
        drive = dict(segment)
        fields = _step(x, {}, surfaces, loads=drive.pop("loads", ()), heaters=drive.pop("heaters", ()))
        if set(drive)-{"dt_s","angular_rad_s2","base_m_s2"}:
            raise ValueError("use named loads, heaters or base drive")
        drive["loads_N"] = fields["loads_N"]
        if "extra_power_W" in fields:
            drive["power_W"] = fields["extra_power_W"]
        drives.append(drive)
    # All thermal strains are increments from each cell's own accepted state.
    result = dict(structure=structure, thermal=dict(initial_K=temperature, reference_K=next(iter(parts.values()))["ref"]),
                  preload=preload, stops="preload_faces", base_impulse=True,
                  sparse_modes=sparse_modes, segments=drives)
    if search:
        result["stops"] = dict(preload_faces=True, search="follower")
        if reentry:
            result["stops"]["reentry"] = True
        if current_area:
            result["stops"]["current_area"] = True
    if type(hold_fixed) is not bool:
        raise ValueError("use boolean hold_fixed")
    if hold_fixed:
        held = {}
        for name, p in parts.items():
            loads = (step.get("loads") or {}).get(name, {})
            for group, value in (loads.get("fixed_K") or {}).items():
                for i in p["data"]["node_sets"][group]:
                    held[str(i+p["start"])] = value
        if not held:
            raise ValueError("hold_fixed requires fixed_K on the last follower step")
        result["thermal"]["fixed_K"] = held
    for key, law, slope in (("capacity_law", capacity_law, "slope_J_m3K2"),
                            ("conductivity_law", conductivity_law, "slope_W_mK2")):
        if law is not None:
            keys = (slope, "reference_K", "range_K")
            if set(law) != set(parts) or any(set(v) != set(keys) for v in law.values()):
                raise ValueError(f"give {key} per follower body with {keys}")
            result["thermal"][key] = {k:[law[name][k] for name in parts] for k in keys}
    if observations:
        result["readout"] = dict(observations=observations,
                                 surfaces=[[list(k),v] for k,v in surfaces.items()])
    return result


def operators(x, p):
    """Recover the saved source and target traces without a new search."""
    from .follower_contact import _search
    data = p["projection"]
    pairs, samples = data["pairs"], data["samples"]
    _search({law[k]: {} for law in pairs for k in ("source","target")}, pairs, allow_friction=True)
    n = len(samples)
    idx = _indices([s["pair"] for s in samples], len(pairs), "pair")
    missing = np.array([s["target_shape"] is None for s in samples], bool)
    # Pad absent stencils only for assembly. Their entire jump row is zero.
    padded = [s["nodes"]*2 if off else s["nodes"] for s,off in zip(samples,missing)]
    nodes = _indices(np.ravel(padded), len(x), "nodes").reshape(n,6)
    area = _array([s["area_m2"] for s in samples], (n,), "area")
    w = _array([s["source_shape"] for s in samples], (n,3), "source_shape")
    v = _array([s["target_shape"] if not off else w[i] for i,(s,off) in
                enumerate(zip(samples,missing))], (n,3), "target_shape")
    if (not n or np.any(area<=0) or any(len(set(row)) != (3 if off else 6)
                                        for row,off in zip(nodes,missing))
            or any(np.any(a<0) or np.any(abs(a.sum(axis=1)-1)>1e-12) for a in (w,v))):
        raise ValueError("invalid follower projection")
    current = x+_array(p["displacement_m"], x.shape, "displacement_m")
    a,b,c = current[nodes[:,3:]].transpose(1,0,2)
    normal = np.cross(b-a,c-a)
    norm = np.linalg.norm(normal,axis=1)
    if np.any(norm<=0):
        raise ValueError("collapsed follower face")
    normal /= norm[:,None]
    pos = np.einsum("ij,ijk->ik", w, current[nodes[:,:3]])
    weights = np.c_[w,-v]
    weights[missing] = 0.
    jump = csr_matrix((weights.ravel(), nodes.ravel(), np.arange(n+1)*6), shape=(n,len(x)))
    params, share = _parameters(pairs, idx)
    return idx, area, normal, params, jump, pos, share


def _parameters(pairs, idx):
    parameters, share = [], []
    for i in idx:
        law = pairs[i]
        f = law.get("friction", {})
        kn = law["kn_Pa_m"]
        parameters.append([kn,f.get("kt_Pa_m", kn),f.get("mu",0.),0.,0.,
                           law["h_W_m2K"],law.get("slope_W_KN",0.),0.,1.])
        share.append(f.get("heat_to_source", .5))
    return np.asarray(parameters).T, np.asarray(share)


class Tracking:
    """Refresh a fixed set of material samples after each accepted interval."""

    def __init__(self, faces, projection, x):
        from .follower_contact import _search
        self.x = x
        self.current_area = False
        self.pairs = projection["pairs"]
        self.samples = projection["samples"]
        self.skins = {k:np.asarray(v) for k,v in projection["skins"].items()}
        self.options = _search(self.skins, self.pairs, allow_friction=True)
        self.lookup = {(law["source"],law["target"]): i for i,law in enumerate(self.pairs)}
        self.target = [None if s["target_face"] is None else [s["pair"],s["target_face"]]
                       for s in self.samples]
        self.preload = faces.jump.T @ (faces.area[:,None]*(
            faces.p0[:,None]*faces.normal + faces.q0)).ravel()
        self.reference = .5*(faces.k @ np.minimum(faces.gap,0.)**2
                            + (faces.area/faces.params[1]) @ (faces.q0**2).sum(axis=1))
        faces.q = faces.q0.copy()
        faces.q0 = np.zeros_like(faces.q)

    def remember(self, faces, u, time):
        self.entry_time = time
        for i,depth in enumerate(faces.depth(u)):
            if depth <= 0:
                continue
            pair = self.target[i][0]
            law = self.pairs[pair].get("friction", {})
            if law.get("reentry_rate_per_s") is not None:
                self.memory[i] = dict(pair=pair,normal=faces.normal[i].tolist(),
                                      shear=faces.q[i].tolist(),time_s=time)

    def recover(self, faces, u, time):
        restored = []
        for i,depth in enumerate(faces.depth(u)):
            old = self.memory[i]
            if old is None or self.target[i] is None:
                continue
            if old["pair"] != self.target[i][0]:
                self.memory[i] = None
                continue
            if depth <= 0:
                continue
            self.memory[i] = None
            if old["time_s"] == self.entry_time:
                continue
            rate = self.pairs[old["pair"]]["friction"]["reentry_rate_per_s"]
            a,b = np.asarray(old["normal"]),faces.normal[i]
            if 1+a @ b < 1e-10:
                raise ValueError("ambiguous reentry rotation, reduce dt_s")
            q = np.asarray(old["shear"])
            q = (q - (q @ b)/(1+a @ b)*(a+b))*np.exp(-rate*(time-old["time_s"]))
            faces.q[i] = q
            restored.append(i)
        return restored

    def map(self, faces, u):
        from scipy.sparse import eye, kron
        from .follower_contact import _nearest, _skin
        current = self.x + (faces.offset+u).reshape(self.x.shape)
        skins = {k:_skin(v,current,np.ones(len(current))) for k,v in self.skins.items()}
        target, positions, indices, normals, gaps, columns, weights = ([] for _ in range(7))
        for i, sample in enumerate(self.samples):
            law = self.pairs[sample["pair"]]
            source = law["source"]
            left = skins[source]
            face = sample["face"]
            nodes = left["rows"][face]
            if self.current_area:
                faces.area[i] = left["area"][face]*law.get("area_fraction",1.)/3
            w = sample["source_shape"]
            point = w @ left["tri"][face]
            positions.append(point)
            options = self.options[source]
            if "area_fraction" in law:
                options = {law["target"]:law}
            hit = _nearest(point,left["n"][face],skins,options)
            if not hit:
                target.append(None)
                indices.append(-1)
                normals.append(-left["n"][face])
                gaps.append(0.)
                columns.extend([0]*6)
                weights.extend([0.]*6)
                faces.q[i] = 0.
                continue
            (_, name, j, gap, shape), _ = hit
            patch = self.lookup[source,name]
            normal = skins[name]["n"][j]
            old = self.target[i]
            if old is None or old[0] != patch:
                faces.q[i] = 0.
            else:
                # Parallel transport the accepted shear across a triangle edge.
                a = faces.normal[i]
                if 1+a @ normal < 1e-10:
                    raise ValueError("ambiguous normal rotation, reduce dt_s")
                faces.q[i] -= (faces.q[i] @ normal)/(1+a @ normal)*(a+normal)
            target.append([patch,j])
            indices.append(patch)
            normals.append(normal)
            gaps.append(gap)
            columns.extend([*nodes,*skins[name]["rows"][j]])
            weights.extend([*w,*(-shape)])
        n = len(target)
        self.target, self.positions = target, np.asarray(positions)
        faces.pos = self.positions
        faces.index = np.array(indices)
        faces.normal = np.array(normals)
        self.columns, self.weights = columns, weights
        faces.G = csr_matrix((weights,columns,6*np.arange(n+1)),shape=(n,len(current)))
        faces.jump = kron(faces.G,eye(3),format="csr")
        trace = csr_matrix((-faces.normal.ravel(),np.arange(3*n),3*np.arange(n+1)),
                           shape=(n,3*n))
        faces.B = trace @ faces.jump
        faces.params, faces.share = _parameters(self.pairs,np.maximum(faces.index,0))
        faces.params[5:8,faces.index < 0] = 0.
        faces.k = faces.params[0]*faces.area
        faces.gap = np.asarray(gaps) + faces.B @ u
        faces.local = faces.params.copy()
        faces.local[3] = faces.gap

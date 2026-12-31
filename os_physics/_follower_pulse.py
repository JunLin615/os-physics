"""Freeze a follower equilibrium at its final material projections."""
import numpy as np
from scipy.sparse import csr_matrix

from .frame import _array, _indices
from .overlap import TRIANGLE_RULE


def export(parts, bodies, pairs, row, step, frame, *, rho_kg_m3, segments,
           viscous_s=None, observations=None, sparse_modes=None):
    from .follower_solid import _release
    from .import_contact import _step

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
        if b is None:
            raise ValueError("coupled pulse needs every source site mapped at handoff")
        index = lookup[a,b]
        left = skins[a][site["face"]]
        right = skins[b][site["target_face"]]
        w = TRIANGLE_RULE[site["quadrature"]%3]
        area = site["area_m2"]
        samples.append(dict(pair=index, nodes=np.r_[left,right].tolist(), area_m2=area,
                            source_shape=w.tolist(), target_shape=site["target_shape"]))
        gap.append(site["gap_m"])
        pressure.append(site["pressure_Pa"])
        shear.append((np.asarray(site.get("tangential_N", [0.,0.,0.]))/area).tolist())

    preload = dict(patches=[], foundations=[], joints=[], ties=[], shortening_m=[],
                   displacement_m=offset, stress_Pa=stress, time_s=row["time_s"],
                   effective_gap_m=gap, pressure_Pa=pressure, shear_Pa=shear,
                   projection=dict(samples=samples, pairs=pairs))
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
    nodes = _indices(np.ravel([s["nodes"] for s in samples]), len(x), "nodes").reshape(n,6)
    area = _array([s["area_m2"] for s in samples], (n,), "area")
    w, v = [_array([s[k] for s in samples], (n,3), k) for k in ("source_shape","target_shape")]
    if (not n or np.any(area<=0) or any(len(set(row)) != 6 for row in nodes)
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
    jump = csr_matrix((np.c_[w,-v].ravel(), nodes.ravel(), np.arange(n+1)*6), shape=(n,len(x)))
    parameters, share = [], []
    for i in idx:
        law = pairs[i]
        f = law.get("friction", {})
        kn = law["kn_Pa_m"]
        parameters.append([kn,f.get("kt_Pa_m", kn),f.get("mu",0.),0.,0.,
                           law["h_W_m2K"],law.get("slope_W_KN",0.),0.,1.])
        share.append(f.get("heat_to_source", .5))
    return idx, area, normal, np.asarray(parameters).T, jump, pos, np.asarray(share)

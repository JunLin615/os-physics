"""Sparse, linear and quadratic tetrahedral thermoelasticity."""
from itertools import combinations
import numpy as np

from ._axes import material_axes
from . import _sparse, _stiffness_law


def _element(x, E_Pa=None, nu=None, alpha_per_K=0, rho_kg_m3=0, elasticity=None):
    if rho_kg_m3 < 0:
        raise ValueError("check E_Pa, nu, rho_kg_m3")
    D = _constitutive(E_Pa, nu, elasticity)
    edges = x[1:] - x[0]
    if np.linalg.matrix_rank(edges) != 3:
        raise ValueError("degenerate tetrahedron")
    volume = abs(np.linalg.det(edges)) / 6
    grad = np.linalg.inv(edges).T
    grad = np.vstack((-grad.sum(axis=0), grad))
    B = _strain_matrix(grad)
    return volume, B, D, alpha_per_K, rho_kg_m3


def _constitutive(E_Pa, nu, elasticity):
    if elasticity is not None and (E_Pa is not None or nu is not None):
        raise ValueError("choose elasticity or isotropic E_Pa and nu")
    if elasticity is None and (E_Pa is None or nu is None or E_Pa <= 0 or not -1 < nu < .5):
        raise ValueError("check E_Pa, nu, rho_kg_m3")
    if elasticity is not None:
        from ._elastic import stiffness
        return stiffness(elasticity)
    mu = E_Pa / (2*(1+nu))
    D = np.diag([2*mu]*3 + [mu]*3)
    D[:3, :3] += 2*mu*nu / (1-2*nu)
    return D


def _strain_matrix(grad):
    B = np.zeros((*grad.shape[:-2], 6, 3*grad.shape[-2]))
    for i in range(3):
        B[..., i, i::3] = grad[..., i]
        j = (i+1) % 3
        B[..., i+3, i::3] = grad[..., j]
        B[..., i+3, j::3] = grad[..., i]
    return B


_PAIRS = tuple(combinations(range(4), 2))


def _quadratic_B(grad, bary):
    """Strain operator at one barycentric point or a batch (..., 4)."""
    corners = (4*bary[..., None]-1)*grad
    edges = [4*(bary[..., i, None]*grad[j]+bary[..., j, None]*grad[i]) for i,j in _PAIRS]
    return _strain_matrix(np.concatenate((corners, np.stack(edges, axis=-2)), axis=-2))


def _assemble(nodes_m, tetrahedra, materials, material_ids, fixed, frame,
          loads_N=None, gravity_m_s2=(0,0,0), delta_K=None, tractions=(), order=1, alpha_laws=None,
          section_data=None, stiffness_laws=None, midpoint_loads_N=()):
    """Centroid stress in xx, yy, zz, xy, yz, zx order. DOFs xyz per node."""
    x = np.asarray(nodes_m, float)
    cells = np.asarray(tetrahedra)
    n = len(x)
    if not frame or x.shape != (n,3) or not n or not np.isfinite(x).all():
        raise ValueError("need named frame and finite xyz nodes")
    if (cells.shape != (len(cells),4) or not cells.size or cells.dtype.kind not in "iu"
            or cells.min() < 0 or cells.max() >= n or len(cells) != len(material_ids)
            or len(np.unique(np.sort(cells, axis=1), axis=0)) != len(cells)):
        raise ValueError("provide unique four-node cells and matching material_ids")
    delta = np.zeros(n) if delta_K is None else np.asarray(delta_K, float)
    f = np.zeros_like(x) if loads_N is None else np.array(loads_N, float)
    g = np.asarray(gravity_m_s2, float)
    if delta.shape != (n,) or f.shape != x.shape or g.shape != (3,):
        raise ValueError("provide one delta_K and one xyz load per node, xyz gravity")
    if any(type(i) is not int or not 0 <= i < 3*n for i in fixed):
        raise ValueError("fixed requires zero-based xyz DOFs")
    if type(order) is not int or order not in (1, 2):
        raise ValueError("order must be 1 or 2")
    edge_ids = {}
    if order == 2:
        edges = sorted({tuple(sorted(pair)) for cell in cells for pair in combinations(cell,2)})
        edge_ids = {pair: n+i for i,pair in enumerate(edges)}
        f = np.vstack((f, np.zeros((len(edges),3))))
        locked = set(fixed)
        fixed = list(fixed) + [3*m+j for (a,b),m in edge_ids.items() for j in range(3)
                               if 3*a+j in locked and 3*b+j in locked]
        # Symmetric degree-two rule, equal volume weights.
        rule = .25 + (np.eye(4)-.25)/np.sqrt(5)
    for pair, load in midpoint_loads_N:
        value = np.asarray(load, float)
        if (len(pair) != 2 or any(type(i) is not int for i in pair)
                or tuple(sorted(pair)) not in edge_ids
                or value.shape != (3,) or not np.isfinite(value).all()):
            raise ValueError("midpoint_loads_N requires a quadratic edge and finite xyz force")
        f[edge_ids[tuple(sorted(pair))]] += value
    if len(tractions):
        tips = {}
        for cell in cells:
            for j in range(4):
                key = tuple(sorted((*cell[:j], *cell[j+1:])))
                tips[key] = None if key in tips else cell[j]
    for face, traction in tractions:
        ids = np.asarray(face)
        if ids.shape != (3,) or ids.dtype.kind not in "iu" or len(set(face)) != 3:
            raise ValueError("traction needs an exterior triangle and xyz Pa or pressure_Pa")
        tip = tips.get(tuple(sorted(face)))
        if tip is None:
            raise ValueError("traction needs an exterior triangle and xyz Pa or pressure_Pa")
        a,b,c = x[ids]
        cross = np.cross(b-a, c-a)
        area = np.linalg.norm(cross)/2
        if isinstance(traction, dict):
            if set(traction) != {"pressure_Pa"} or not area:
                raise ValueError("need pressure_Pa on a nondegenerate exterior face")
            pressure = np.asarray(traction["pressure_Pa"], float)
            if pressure.shape not in ((), (3,)):
                raise ValueError("give scalar or three vertex pressure_Pa values")
            inward = np.sign(cross @ (x[tip]-a))*cross/(2*area)
            values = pressure[..., None]*inward
        else:
            values = np.asarray(traction, float)
            if values.shape not in ((3,), (3,3)):
                raise ValueError("traction needs an exterior triangle and xyz Pa")
        if not np.isfinite(values).all():
            raise ValueError("traction must be finite in Pa")
        if order == 2:
            mids = [edge_ids[tuple(sorted(pair))] for pair in combinations(face,2)]
        if values.ndim == 1:
            f[mids if order == 2 else ids] += values * (area/3)
        elif order == 1:
            f[ids] += (area/12)*(values + values.sum(axis=0))
        else:
            # Exact averages of quadratic shape functions times linear
            # barycentric coordinates. Edge order is 01, 02, 12.
            total = values.sum(axis=0)
            f[ids] += (area/60)*(3*values - total)
            f[mids] += (area/15)*(2*total - values[::-1])
    if section_data is not None:
        section_data["thermal"] = np.zeros_like(f)
        if section_data.get("audit"):
            section_data["external"] = f.copy()
    blocks = []
    records = []
    for ids, mid in zip(cells, material_ids):
        if type(mid) is not int or not 0 <= mid < len(materials):
            raise ValueError("invalid material index")
        V,B,D,alpha,rho = _element(x[ids], **materials[mid])
        if g.any() and not rho:
            raise ValueError("gravity requires positive rho_kg_m3")
        if alpha_laws is None:
            expansion, law = alpha*np.array([1,1,1,0,0,0]), None
        else:
            expansion, law = alpha_laws[mid]
        d = delta[ids]
        stiffness = stiffness_laws[mid] if stiffness_laws else None
        if stiffness is not None:
            b, lower, upper = stiffness
            if not np.all((d >= lower) & (d <= upper)):
                raise ValueError("delta_K outside stiffness_law range")
            if not b.any() or np.all(d == d[0]):
                D = D+b*d[0]
                stiffness = None
        strain = d.mean()*expansion
        if law is not None:
            # Integrate tangent alpha from the stress-free state. The
            # centroid stress uses the true local strain. For loads only,
            # project d² onto P1, preserving moments against every B entry.
            slope, lo, hi = law
            if not np.all((d >= lo) & (d <= hi)):
                raise ValueError(f"delta_K outside alpha_law range on material {mid}")
            second = .5*slope
            strain = strain + second*d.mean()**2
            # Solve M p = <lambda d²>, M_ij = (1+delta_ij)/20.
            total = d.sum()
            projected = d*(total+d)/3 - (total**2 + d @ d)/30
        if order == 2:
            mids = [edge_ids[tuple(sorted(pair))] for pair in combinations(ids,2)]
            local = np.r_[ids,mids]
            grad = B[:3].reshape(3,4,3).diagonal(axis1=0,axis2=2)
            B = _quadratic_B(grad, np.full(4,.25))
            if stiffness is None:
                samples = [(op, (q @ d)*expansion) for q, op in zip(rule, _quadratic_B(grad, rule))]
                if law is not None:
                    samples = [(op, e + second*(q @ projected)) for q, (op, e) in zip(rule, samples)]
            weights = np.array([-.05]*4+[.2]*6)
        else:
            local = ids
            samples = [(B,strain)]
            weights = np.full(4,.25)
            if law is not None:
                samples = [(B, expansion*d.mean() + second*projected.mean())]
        dofs = (3*local[:, None]+np.arange(3)).ravel()
        f[local] += V*rho*weights[:,None]*g
        if section_data is not None and section_data.get("audit"):
            section_data["external"][local] += V*rho*weights[:,None]*g
        if stiffness is not None:
            block, expansion_force = _stiffness_law.integrate(
                B, grad if order == 2 else None, D, d, expansion, law, stiffness, V)
            D = D+stiffness[0]*d.mean()
            f[local] += expansion_force
            if section_data is not None:
                section_data["thermal"][local] += expansion_force
        else:
            block = np.zeros((len(dofs),len(dofs)))
            for op, thermal in samples:
                term = V/len(samples) * op.T @ D
                block += term @ op
                expansion_force = (term @ thermal).reshape(-1,3)
                f[local] += expansion_force
                if section_data is not None:
                    section_data["thermal"][local] += expansion_force
        blocks.append(block)
        records.append((dofs,B,D,strain,V))
    K = _sparse.matrix([r[0] for r in records], blocks, f.size)
    del blocks
    free = np.setdiff1d(np.arange(f.size), fixed)
    return x, K, f.ravel(), free, records, edges if order == 2 else None


def _foundation(x, cells, edges, foundations, size, patches=None):
    """Consistent surface stiffness for distributed bilateral springs."""
    from collections import Counter
    exterior = Counter(tuple(sorted(face)) for cell in cells for face in combinations(cell, 3))
    indices, blocks = [], []
    # Area averages of N_i N_j on a triangle. For quadratics, vertex
    # functions are l_i (2 l_i - 1), edge functions 4 l_i l_j.
    if edges is None:
        mass = (np.eye(3) + 1)/12
    else:
        mids = {tuple(edge): len(x)+i for i,edge in enumerate(edges)}
        mass = np.array([[6,-1,-1,0,0,-4], [-1,6,-1,0,-4,0], [-1,-1,6,-4,0,0],
                         [0,0,-4,32,16,16], [0,-4,0,16,32,16], [-4,0,0,16,16,32]])/180
    for patch in foundations:
        direction = travel = None
        if set(patch)-{"travel_m"} == {"faces", "direction", "stiffness_N_m3"}:
            vector = patch["direction"]
            if (not isinstance(vector, (list, tuple)) or len(vector) != 3
                    or any(type(v) not in (float, int) for v in vector)
                    or not 0 < max(map(abs, vector)) < np.inf or not all(map(np.isfinite, vector))):
                raise ValueError("finite nonzero foundation direction required")
            direction = np.array(vector, float)/max(map(abs, vector))
            direction /= np.linalg.norm(direction)
            kn = kt = patch["stiffness_N_m3"]
            if "travel_m" in patch:
                if patches is None:
                    raise ValueError("foundation travel_m applies only to static equilibrium")
                if not isinstance(patch["travel_m"], (list, tuple)):
                    raise ValueError("travel_m needs vertex and signed displacement pairs")
                travel = {}
                for pair in patch["travel_m"]:
                    if not isinstance(pair, (list, tuple)) or len(pair) != 2:
                        raise ValueError("travel_m needs vertex and signed displacement pairs")
                    node, value = pair
                    if (type(node) is not int or node in travel or type(value) not in (int, float)
                            or not np.isfinite(value)):
                        raise ValueError("travel_m needs unique vertex numbers and finite signed metres")
                    travel[node] = value
                if set(travel) != {i for face in patch["faces"] for i in face}:
                    raise ValueError("travel_m must cover exactly the foundation vertices")
        elif set(patch) == {"faces", "stiffness_N_m3"}:
            kn = kt = patch["stiffness_N_m3"]
        elif set(patch) == {"faces", "normal_N_m3", "tangent_N_m3"}:
            kn, kt = patch["normal_N_m3"], patch["tangent_N_m3"]
        else:
            raise ValueError("give stiffness_N_m3 or both normal_N_m3 and tangent_N_m3")
        if (not patch["faces"] or any(type(k) not in (int, float) or not 0 <= k < np.inf
                                      for k in (kn, kt)) or max(kn, kt) == 0):
            raise ValueError("give nonnegative stiffness, at least one positive, and exterior faces")
        start = len(indices)
        areas, offsets = [], []
        for face in patch["faces"]:
            if any(type(i) is not int for i in face) or exterior.pop(tuple(sorted(face)), 0) != 1:
                raise ValueError("each foundation triangle must be exterior and used once")
            ids = sorted(face)
            a, b, c = x[ids]
            normal = np.cross(b-a, c-a)
            area = np.linalg.norm(normal)/2
            areas.append(area)
            normal /= 2*area
            nn = np.outer(normal, normal)
            tensor = kt*np.eye(3) if kn == kt else kn*nn + kt*(np.eye(3)-nn)
            if direction is not None:
                tensor = kn*np.outer(direction, direction)
            if travel is not None:
                values = [travel[i] for i in ids]
                if edges is not None:
                    values += [.5*travel[i]+.5*travel[j] for i,j in combinations(ids,2)]
                offsets.append(np.outer(values, direction).ravel())
            if edges is not None:
                ids += [mids[pair] for pair in combinations(ids,2)]
            indices.append((3*np.asarray(ids)[:,None]+np.arange(3)).ravel())
            blocks.append(np.kron(area*mass, tensor))
        if patches is not None:
            patches.append((np.asarray(indices[start:]), np.asarray(blocks[start:]), np.asarray(areas),
                            np.asarray(offsets) if offsets else None))
    return _sparse.matrix(indices, blocks, size)


def _expansion(params):
    """Compile free strain and tangent slope to engineering shear components."""
    axes = None
    if "principal_expansion" in params:
        spec = params.pop("principal_expansion")
        if ("alpha_per_K" in params or not isinstance(spec, dict)
                or set(spec) - {"rotvec_rad"} != {"axes", "alpha_per_K"}):
            raise ValueError("use principal_expansion with axes and alpha_per_K instead of scalar alpha")
        axes = material_axes(spec, "principal_expansion")
        base = spec["alpha_per_K"]
    else:
        base = params.pop("alpha_per_K", 0.)

    def components(values, axes):
        a = np.asarray(values)
        if (a.shape != (() if axes is None else (3,)) or a.dtype.kind not in "iuf"
                or not np.isfinite(a).all()):
            raise ValueError("thermal expansion requires finite scalar or three principal coefficients")
        if axes is None:
            return float(a)*np.array([1.,1.,1.,0.,0.,0.])
        tensor = axes.T @ np.diag(a) @ axes
        return np.r_[np.diag(tensor), 2*tensor[[0,1,2], [1,2,0]]]

    law = params.pop("alpha_law", None)
    if law is not None:
        if not isinstance(law, dict) or set(law) - {"axes", "rotvec_rad"} != {"slope_per_K2", "range_delta_K"}:
            raise ValueError("alpha_law needs slope_per_K2 and range_delta_K")
        limits = law["range_delta_K"]
        if (not isinstance(limits, (list, tuple)) or len(limits) != 2
                or any(type(v) not in (float, int) or not np.isfinite(v) for v in limits)
                or not limits[0] <= 0 <= limits[1] or limits[0] == limits[1]):
            raise ValueError("alpha_law needs finite increasing range including zero")
        if "rotvec_rad" in law and "axes" not in law:
            raise ValueError("alpha_law needs explicit axes with rotvec_rad")
        slope_axes = material_axes(law, "alpha_law") if "axes" in law else axes
        law = (components(law["slope_per_K2"], slope_axes), *limits)
    return components(base, axes), law


def solve(nodes_m, tetrahedra, materials, material_ids, fixed, frame,
          loads_N=None, gravity_m_s2=(0,0,0), delta_K=None, tractions=(), order=1, foundations=(), prescribed_m=(),
          traction_jump_count=0, force_sections=None, strain_gauges=None, rollers=(), stops=(), midpoint_axes=None, energy_audit=False,
          midpoint_loads_N=(), cell_mean_K=None, cell_variance_K2=None, stop_bounds_depth=None,
          stop_observations=None, stop_secant_segments=None, stop_gap_errors_m=None, cell_covariance_K=None,
          stop_stiffness_relative_errors=None, thermal_regions=None, stop_support_error_m=None,
          thermal_region_weights=None, surface_membrane=None):
    """Stress at centroid or cell average with cell_mean_K. DOFs xyz per node."""
    if stop_stiffness_relative_errors is not None and (
            stop_observations is None or not isinstance(stop_stiffness_relative_errors, list)
            or len(stop_stiffness_relative_errors) != len(stops)
            or any(type(e) not in (int, float) or not 0 <= e < 1 or (e and "gap_m" not in spec)
                   for e, spec in zip(stop_stiffness_relative_errors, stops))):
        raise ValueError("stop_stiffness_relative_errors needs observations and one limit in [0,1) "
                         "per stop, zero for bilateral guides")
    if stop_gap_errors_m is not None and (
            stop_observations is None or not isinstance(stop_gap_errors_m, list)
            or len(stop_gap_errors_m) != len(stops)
            or any(type(e) not in (int, float) or not 0 <= e <= spec.get("gap_m", 0.)
                   for e, spec in zip(stop_gap_errors_m, stops))):
        raise ValueError("stop_gap_errors_m needs observations and one error limit in [0,gap] per stop")
    if stop_secant_segments is not None and (stop_observations is None
            or type(stop_secant_segments) is not int or stop_secant_segments < 1):
        raise ValueError("stop_secant_segments requires observations and a positive integer")
    if stop_observations is not None and (stop_bounds_depth is None
            or not isinstance(stop_observations, dict) or not stop_observations):
        raise ValueError("stop_observations requires stop_bounds_depth and named displacement readings")
    if stop_bounds_depth is not None and (
            type(stop_bounds_depth) is not int or stop_bounds_depth < 0
            or not any("gap_m" in stop for stop in stops)):
        raise ValueError("stop_bounds_depth needs a nonnegative integer and a unilateral stop")
    if type(traction_jump_count) is not int or traction_jump_count < 0:
        raise ValueError("traction_jump_count requires a nonnegative integer")
    imposed = dict.fromkeys(fixed, 0.)
    for dof, value in prescribed_m:
        if (type(dof) is not int or not 0 <= dof < 3*len(nodes_m)
                or type(value) not in (int,float) or not np.isfinite(value)):
            raise ValueError("prescribed_m requires vertex DOF and finite displacement in metres")
        if imposed.setdefault(dof, value) != value:
            raise ValueError(f"conflicting prescribed displacement at DOF {dof}")
    elastic, laws, stiffness_laws = [], [], []
    for material in materials:
        params = dict(material)
        laws.append(_expansion(params))
        stiffness_laws.append(_stiffness_law.law(params))
        elastic.append(params)
    if type(energy_audit) is not bool:
        raise ValueError("energy_audit requires a boolean")
    section_data = dict(audit=energy_audit) if force_sections is not None or energy_audit else None
    x, K, f, free, records, edges = _assemble(
        nodes_m, tetrahedra, elastic, material_ids, list(imposed), frame,
        loads_N, gravity_m_s2, delta_K, tractions, order, laws, section_data, stiffness_laws,
        midpoint_loads_N)
    variance = covariance = None
    if thermal_region_weights is not None and thermal_regions is None:
        raise ValueError("thermal_region_weights requires thermal_regions")
    if thermal_regions is not None and cell_variance_K2 is None:
        raise ValueError("thermal_regions requires cell_mean_K and cell_variance_K2")
    if cell_covariance_K is not None and (cell_mean_K is None or order != 2):
        raise ValueError("cell_covariance_K requires quadratic displacement and cell_mean_K")
    if cell_variance_K2 is not None and cell_mean_K is None:
        raise ValueError("cell_variance_K2 requires cell_mean_K")
    if cell_mean_K is not None:
        if (delta_K is not None or any(law is not None for _, law in laws)
                or any(law is not None for law in stiffness_laws)):
            raise ValueError("cell_mean_K requires constant properties and no nodal delta_K")
        if force_sections is not None or strain_gauges is not None or traction_jump_count:
            raise ValueError("cell means alone cannot resolve face tractions or gauges")
        means = np.asarray(cell_mean_K)
        if (means.shape != (len(records),) or means.dtype.kind not in "iuf"
                or not np.isfinite(means).all()):
            raise ValueError("one finite cell_mean_K per tetrahedron required")
        if cell_variance_K2 is not None or energy_audit:
            variance = np.asarray(cell_variance_K2)
            if (variance.shape != means.shape or variance.dtype.kind not in "iuf"
                    or not np.isfinite(variance).all() or np.any(variance < 0)):
                raise ValueError("provide nonnegative cell_variance_K2 per cell for energy")
        if order == 2:
            covariance = np.asarray(cell_covariance_K)
            if (covariance.shape != (len(records), 4) or covariance.dtype.kind not in "iuf"
                    or not np.isfinite(covariance).all()):
                raise ValueError("P2 needs four finite cell_covariance_K entries per tetrahedron")
            covariance = covariance.astype(float)
            limit = 512*np.finfo(float).eps
            if np.any(abs(covariance.sum(axis=1)) > limit*abs(covariance).sum(axis=1)):
                raise ValueError("cell_covariance_K must sum to zero on each tetrahedron")
            explained = 20*(covariance**2).sum(axis=1)
            if variance is not None and np.any(variance < explained*(1-limit)):
                raise ValueError("cell_variance_K2 cannot be smaller than the projected variance")
        # The centroid B is the mean B. For P2 add the covariance
        # with its affine variation, leaving the recorded strain a mean.
        for j, (ids, B, D, _, V) in enumerate(records):
            strain = means[j]*laws[material_ids[j]][0]
            f[ids] += V*(B.T @ D @ strain)
            if order == 2:
                vertices = x[np.asarray(tetrahedra[j])]
                inv = np.linalg.inv(vertices[1:]-vertices[0]).T
                grad = np.vstack((-inv.sum(axis=0), inv))
                correction = np.einsum("i,ijk->jk", covariance[j], _quadratic_B(grad, np.eye(4)))
                f[ids] += V*(correction.T @ D @ laws[material_ids[j]][0])
            records[j] = (ids, B, D, strain, V)
    if midpoint_axes is not None:
        if edges is None or not isinstance(midpoint_axes,list):
            raise ValueError("midpoint_axes requires a list on quadratic solids")
        allowed = set()
        for entry in midpoint_axes:
            if (not isinstance(entry,list) or len(entry)!=3 or any(type(i) is not int for i in entry)
                    or not 0 <= entry[2] < 3):
                raise ValueError("give midpoint_axes as [vertex_a,vertex_b,axis]")
            a,b,j = entry
            allowed.add((min(a,b),max(a,b),j))
        inferred = {(a,b,j):3*m+j for m,(a,b) in enumerate(edges,len(x)) for j in range(3)
                    if 3*a+j in imposed and 3*b+j in imposed}
        if len(allowed)!=len(midpoint_axes) or not allowed.issubset(inferred):
            raise ValueError("midpoint_axes must select unique edges with both endpoints constrained")
        released = [i for key,i in inferred.items() if key not in allowed]
        free = np.union1d(free,np.asarray(released,dtype=int))
    if section_data is not None:
        continuum = K
    if surface_membrane is not None:
        from ._film_trace import stiffness
        if section_data is not None:
            raise ValueError("section and bulk energy audits exclude surface membranes")
        membrane_K = stiffness(x,tetrahedra,edges,f.size,**surface_membrane)
        K = K + membrane_K
    if foundations:
        patches = []
        springs = _foundation(x, np.asarray(tetrahedra), edges, foundations, f.size, patches)
        K = K + springs
        backing = None
        for dofs, blocks, _, offset in patches:
            if offset is not None:
                if backing is None:
                    backing = np.zeros_like(f)
                np.add.at(backing, dofs, np.einsum("eij,ej->ei", blocks, offset))
        if backing is not None:
            f += backing
    u = np.zeros(f.size)
    support = None
    if stop_support_error_m is not None:
        from ._stop_shift import _row

        if rollers or stop_observations is None:
            raise ValueError("stop_support_error_m requires observations and no rollers")
        support = _row(stop_support_error_m, len(u))
        if any(dof not in imposed for dof, _ in stop_support_error_m):
            raise ValueError("support errors apply to fixed or prescribed vertex DOFs")
    if prescribed_m or support is not None:
        for dof, value in imposed.items():
            u[dof] = value
        for m, (a,b) in enumerate(edges or (), len(x)):
            for axis in range(3):
                if (3*a+axis in imposed and 3*b+axis in imposed
                        and (midpoint_axes is None or (a,b,axis) in allowed)):
                    u[3*m+axis] = (u[3*a+axis]+u[3*b+axis])/2
                    if support is not None:
                        support[3*m+axis] = (support[3*a+axis]+support[3*b+axis])/2
    hint = "check rigid modes, disconnected nodes and element conditioning"
    if stops or rollers:
        from ._rollers import project, resultants as guide_forces
        tangent,recovery = project(rollers,len(x),edges,free,u)
        if stops:
            from ._stops import equilibrium
            reaction, supports, iterations, stop_load = equilibrium(stops,x,tetrahedra,edges,K,f,u,tangent,hint)
        elif tangent.shape[1]:
            direct = _sparse.factor(tangent.T @ K @ tangent,hint)
            u += tangent @ direct(tangent.T @ (f-K@u))
    elif len(free):
        direct = _sparse.factor(K[free][:,free], hint)
        u[free] = direct((f-K@u)[free] if prescribed_m else f[free])
    if not stops:
        reaction = K @ u - f
    fields = _fields(frame, x, K, free, records, u, reaction, edges)
    if surface_membrane is not None:
        restoring = -(membrane_K @ u)
        fields["surface_membrane"] = dict(source=surface_membrane["source"],
            elastic_J=float(-.5*u @ restoring), restoring_N=restoring.reshape(-1,3).tolist())
    if cell_mean_K is not None:
        fields.update(stress_location="cell_average", cell_mean_K=means.tolist())
        if covariance is not None:
            fields["cell_covariance_K"] = covariance.tolist()
            if variance is not None:
                fields["unresolved_variance_K2"] = (variance-explained).tolist()
        if variance is not None:
            fields["cell_variance_K2"] = variance.tolist()
        if thermal_regions is not None:
            from ._thermal_regions import readings
            fields["thermal_regions"] = readings(thermal_regions, tetrahedra, x, records, u,
                                                  material_ids, laws, means, variance, covariance)
            if thermal_region_weights is not None:
                from ._thermal_regions import combinations as combine_regions
                fields["thermal_region_weights"] = combine_regions(
                    thermal_region_weights, thermal_regions, fields["thermal_regions"], variance, covariance)
    if stops:
        fields.update(stop_resultants=supports,stop_iterations=iterations)
        if stop_bounds_depth is not None:
            from .stop_bounds import _audit

            faces = [] if stop_observations is not None else None
            for stop, record in zip(stops, supports, strict=True):
                if "gap_m" in stop:
                    record["bounds"] = _audit(x, fields, stop, stop_bounds_depth, faces)
            if faces is not None:
                from ._stop_shift import estimate

                fields["stop_shift"] = estimate(x, tetrahedra, edges, K, f, u, tangent,
                                                stops, faces, stop_observations, stop_bounds_depth,
                                                stop_secant_segments, stop_gap_errors_m,
                                                stop_stiffness_relative_errors, support)
    if rollers:
        coords = x if edges is None else np.vstack((x,x[np.asarray(edges)].mean(axis=1)))
        fields["roller_resultants"],cartesian = guide_forces(rollers,recovery,coords,reaction)
        fields["cartesian_reaction_N"] = cartesian[:len(x)].tolist()
        if edges is not None:
            fields["mid_cartesian_reaction_N"] = cartesian[len(x):].tolist()
        fields["residual_N"] = float(np.max(abs(tangent.T @ reaction),initial=0))
    if force_sections is not None:
        from ._faces import sections
        internal = (continuum @ u).reshape(-1,3) - section_data["thermal"]
        coords = x if edges is None else np.vstack((x, x[np.asarray(edges)].mean(axis=1)))
        fields["force_sections"] = sections(x, np.asarray(tetrahedra), records, u,
                                             material_ids, laws, delta_K, force_sections,
                                             coords, internal, stiffness_laws)
    if strain_gauges is not None:
        from ._faces import gauges
        fields["strain_gauges"] = gauges(x, np.asarray(tetrahedra), records, u, material_ids,
                                          laws, delta_K, strain_gauges, stiffness_laws, frame)
    if traction_jump_count:
        from ._faces import traction
        fields["traction_jumps"] = traction(x, np.asarray(tetrahedra), records, u,
                                             material_ids, laws, delta_K, traction_jump_count, stiffness_laws)
    if foundations:
        coords = x if edges is None else np.vstack((x, x[np.asarray(edges)].mean(axis=1)))
        resultants = []
        restoring = -(springs @ u) if backing is None else np.zeros_like(u)
        for dofs, blocks, areas, offset in patches:
            local = u[dofs]
            slip = local if offset is None else local-offset
            force = -np.einsum("eij,ej->ei", blocks, slip).reshape(-1,3)
            if backing is not None:
                np.add.at(restoring, dofs.ravel(), force.ravel())
            points = coords[dofs[:,::3].ravel()//3]
            # Average shape weights are 1/3 at linear vertices or quadratic
            # edge midpoints. Quadratic vertex weights integrate to zero.
            triangle_means = local[:, -9:].reshape(-1,3,3).mean(axis=1)
            mean = np.average(triangle_means, axis=0, weights=areas)
            resultants.append(dict(area_m2=float(areas.sum()), mean_displacement_m=mean.tolist(),
                                   force_N=force.sum(axis=0).tolist(),
                                   moment_Nm=np.cross(points, force).sum(axis=0).tolist(),
                                   energy_J=float(-.5 * slip.ravel() @ force.ravel())))
        fields["foundation_resultants"] = resultants
        stored = (-.5 * u @ restoring if backing is None else
                  sum(row["energy_J"] for row in resultants))
        fields.update(foundation_force_N=restoring.reshape(-1,3).sum(axis=0).tolist(),
                      foundation_energy_J=float(stored))
    if energy_audit:
        for name,values in (("stop",stop_load if stops else None),
                            ("foundation",restoring if foundations else None)):
            if values is not None:
                fields[name+"_nodal_N"] = values.reshape(-1,3)[:len(x)].tolist()
                if edges is not None:
                    fields["mid_"+name+"_nodal_N"] = values.reshape(-1,3)[len(x):].tolist()
        from ._elastic_energy import report
        fields["elastic_energy"] = report(
            x,np.asarray(tetrahedra),records,u,material_ids,laws,delta_K,stiffness_laws,
            section_data["external"],reaction,fields.get("foundation_energy_J",0.),
            stops,fields.get("stop_resultants",[]),cell_variance_K2=variance,cell_covariance_K=covariance,
            foundation_work_J=float(u @ restoring) if foundations and backing is not None else None)
    return fields


def _fields(frame, x, K, free, records, u, reaction, edges=None):
    n = len(x)
    stresses = [D @ (B @ u[dofs]-strain) for dofs,B,D,strain,V in records]
    displacement = u.reshape(-1,3)
    reactions = reaction.reshape(-1,3)
    extra = {}
    if edges is not None:
        extra = dict(mid_edges=np.array(edges).tolist(),
                     mid_displacement_m=displacement[n:].tolist(), mid_reaction_N=reactions[n:].tolist())
    return dict(frame=frame, dofs=u.size, stiffness_nnz=K.nnz, displacement_m=displacement[:n].tolist(), **extra,
                deformed_m=(x+displacement[:n]).tolist(), stress_Pa=np.array(stresses).tolist(),
                volume_m3=[r[-1] for r in records], reaction_N=reactions[:n].tolist(),
                residual_N=float(np.max(abs(reaction[free]), initial=0)))

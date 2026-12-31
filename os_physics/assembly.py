"""Steady and transient absorbed power to thermoelastic displacement on tetrahedral meshes."""
import numpy as np
from . import solid, transfer, _sparse, _heat_section, _radiation, _conductivity, _capacity
from scipy.sparse import diags


def _conduction(x, cells, material_ids, k, times_s=None, capacity_J_m3K=None, *, law=None):
    n = len(x)
    # Validate connectivity before indexing the thermal operator.
    if (cells.shape != (len(cells),4) or cells.dtype.kind not in "iu" or cells.min()<0
            or cells.max()>=n or len(material_ids) != len(cells)):
        raise ValueError("check tetrahedral connectivity and material_ids")
    blocks = []
    cap = np.zeros(n)
    if times_s is not None:
        cv = np.asarray(capacity_J_m3K, float)
        if cv.shape != (len(k),) or not np.isfinite(cv).all() or np.any(cv <= 0):
            raise ValueError("capacity_J_m3K requires positive volumetric capacity per material")
    operators = []
    for ids, mid in zip(cells, material_ids):
        if type(mid) is not int or not 0 <= mid < len(k):
            raise ValueError("invalid material index")
        edges = x[ids[1:]] - x[ids[0]]
        if np.linalg.matrix_rank(edges) != 3:
            raise ValueError("degenerate tetrahedron")
        grad = np.linalg.inv(edges).T
        grad = np.vstack((-grad.sum(axis=0), grad))
        volume = abs(np.linalg.det(edges))/6
        op = _conductivity.operator(k[mid], grad)
        blocks.append(k[mid]*volume * (grad @ grad.T) if k.ndim == 1 else -volume*(grad @ op))
        if law:
            law.element(mid, grad, volume)
        if times_s is not None:
            cap[ids] += cv[mid]*volume/4
        operators.append(op)
    if law:
        law.blocks = np.asarray(law.blocks)
        law.operators = np.asarray(law.operators)
    H = _sparse.matrix(cells, blocks, n)
    return H, operators, cap


def _straps(specs, n):
    """Two-terminal, massless thermal conductors between vertex ports."""
    if not isinstance(specs, dict) or not specs:
        raise ValueError("provide named thermal_straps")
    edges, values = [], []
    for name, spec in specs.items():
        if (not isinstance(name, str) or not name.strip() or "/" in name
                or set(spec) != {"a", "b", "conductance_W_K"}):
            raise ValueError("each named thermal strap needs a, b and conductance_W_K")
        a, b, g = (spec[k] for k in ("a", "b", "conductance_W_K"))
        if (any(type(i) is not int or not 0 <= i < n for i in (a,b)) or a == b
                or type(g) not in (int,float) or not 0 < g < np.inf):
            raise ValueError("thermal strap requires distinct nodes and positive conductance_W_K")
        edges.append([a,b])
        values.append(g)
    operator = _sparse.matrix(edges, np.array(values)[:,None,None]*np.array([[1,-1],[-1,1]]), n)

    def rates(temp, minus=None):
        return {name: float(g*(temp[a]-temp[b])*(1 if minus is None else int(minus[a])-int(minus[b])))
                for name,(a,b),g in zip(specs,edges,values)}
    return operator, rates


def _isothermal(groups, free):
    """One unknown per free group. P.T sums its physical energy equations."""
    from scipy.sparse import csr_matrix
    n = len(free)
    labels = np.arange(n)
    used = set()
    for group in groups:
        if (not isinstance(group, list) or len(group) < 2
                or any(type(i) is not int or not 0 <= i < n or not free[i] for i in group)
                or len(set(group)) != len(group) or used.intersection(group)):
            raise ValueError("use disjoint isothermal_groups of at least two distinct free nodes")
        used.update(group)
        labels[group] = group[0]
    _, columns = np.unique(labels[free], return_inverse=True)
    rows = np.arange(len(columns))
    return csr_matrix((np.ones(len(rows)), (rows, columns)))


def _boundary(n, fixed_K):
    T = np.zeros(n)
    for i, value in fixed_K.items():
        if isinstance(i,str) and i.isdecimal():
            i = int(i)
        if type(i) is not int or not 0 <= i < n or value <= 0 or T[i]:
            raise ValueError("fixed_K requires unique nodes and positive kelvin")
        T[i] = value
    free = T == 0
    return T, free


def _patch_reader(x, cells):
    from itertools import combinations

    tips = {}
    for cell in cells:
        for face in combinations(cell, 3):
            key = tuple(sorted(face))
            tips[key] = None if key in tips else next(i for i in cell if i not in face)

    def patch(faces):
        faces = np.asarray(faces)
        if (faces.ndim != 2 or faces.shape[1] != 3 or faces.dtype.kind not in "iu"
                or not len(faces)):
            raise ValueError("give exterior triangle indices per thermal patch")
        for face in faces:
            tip = tips.pop(tuple(sorted(face)), None)
            if tip is None:
                raise ValueError("each interface face must be exterior and used once")
            a, b, c = x[face]
            if np.cross(b-a, c-a) @ (x[tip]-a) >= 0:
                raise ValueError("wind interface faces outward")
        nodes, ids = np.unique(faces, return_inverse=True)
        return dict(nodes_m=x[nodes], triangles=ids.reshape(-1,3)), faces

    return patch


def _bath(x, patch, count, faces, h_W_m2K, bath_K):
    """Consistent triangle mass matrix for h(T - bath_K)."""
    _, ids = patch(faces)
    h = 1. if isinstance(h_W_m2K,dict) else float(h_W_m2K)
    temp = np.asarray(bath_K, float)
    if temp.ndim == 0:
        temp = np.full(count, float(temp))
    if not 0 < h < np.inf or temp.shape != (count,) or not (
            np.isfinite(temp).all() and np.all(temp > 0)):
        raise ValueError("give positive h_W_m2K and positive bath_K constant or per interval")
    a, b, c = x[ids].transpose(1, 0, 2)
    areas = np.linalg.norm(np.cross(b-a, c-a), axis=1)/2
    if isinstance(h_W_m2K, dict) and "signed_Pa" in h_W_m2K:
        from .contact_heat import operator as clipped
        if set(h_W_m2K)-{"background_W_m2K"} != {"signed_Pa", "slope_W_m2K_Pa"}:
            raise ValueError("give signed_Pa, slope_W_m2K_Pa and optional background_W_m2K")
        operator = clipped(x, ids, **h_W_m2K)
        weights = np.asarray(operator.sum(axis=1)).ravel()
        if not 0 < weights.sum() < np.inf:
            raise ValueError("clipped bath needs positive total conductance")
        return operator, weights, temp, float(areas.sum())
    if isinstance(h_W_m2K,dict):
        from ._stops import _integration
        depth = h_W_m2K.get("subdivisions",0)
        if type(depth) is not int or not 0<=depth<=5 or set(h_W_m2K)-{"subdivisions"}!={"samples"}:
            raise ValueError("give bath samples with subdivisions from 0 to 5")
        L,w = map(np.array,zip(*_integration(depth)))
        values = np.asarray(h_W_m2K["samples"],float)
        if (values.shape!=(len(ids),len(w)) or not np.isfinite(values).all()
                or np.any(values<0) or not values.any()):
            raise ValueError("provide nonnegative bath coefficients per face sample with some heat transfer")
        ids = np.sort(ids,axis=1)
        blocks = np.einsum("fq,qi,qj->fij",areas[:,None]*values*w,L,L)
    else:
        blocks = (h*areas[:, None, None]/12)*(1 + np.eye(3))
    operator = _sparse.matrix(ids, blocks, len(x))
    weights = np.asarray(operator.sum(axis=1)).ravel()
    return operator, weights, temp, float(areas.sum())


def _thermometer(x, cells, mesh_frame, faces, frame, nodes_m, triangles,
                 response, tolerance_m=1e-10):
    """Integrate a dimensionless response times T using the P1 overlap operator."""
    from . import overlap
    if frame != mesh_frame:
        raise ValueError("use the same thermometer and structure frame")
    density = np.asarray(response, float)
    if (density.shape != (len(nodes_m),) or not np.isfinite(density).all()
            or np.any(density < 0) or not density.any()):
        raise ValueError("thermometer requires nonnegative nonzero nodal response")
    target, ids = _patch_reader(x, cells)(faces)
    sensor = dict(nodes_m=nodes_m, triangles=triangles)
    report = overlap.solve(frame, sensor, target, flux_W_m2=density,
                           tolerance_m=tolerance_m, require_full=False)
    if report["a"]["uncovered_faces"]:
        raise ValueError("incomplete thermometer coverage, check faces, frame and sensor extent")
    weights = np.asarray(report["b"]["power_W"])
    integral = weights.sum()
    if not 0 < integral < np.inf:
        raise ValueError("unresolved thermometer response integral")
    weights /= integral
    indices = np.unique(ids)
    return dict(frame=frame, indices=indices.tolist(), weights=weights.tolist(),
                area_m2=report["area_m2"], response_integral_m2=float(integral),
                centroid_m=(weights @ x[indices]).tolist(), plane_error_m=report["plane_error_m"])


def _interfaces(x, cells, frame, interfaces, patch=None, *, allow_empty=False):
    """Build sparse temperature jump operators at common-face quadrature points."""
    from scipy.sparse import coo_matrix
    from . import overlap
    if patch is None:
        patch = _patch_reader(x, cells)

    def build(a, b, h_W_m2K, tolerance_m=1e-10, overlap_m2=None,
              gradient_W_m3K=None, origin_m=None):
        if not 0 < h_W_m2K < np.inf:
            raise ValueError("give a positive finite interface conductance per area")
        left, ia = patch(a)
        right, ib = patch(b)
        if np.intersect1d(ia, ib).size:
            raise ValueError("use separate node indices across thermal interfaces")
        report = overlap.solve(frame, left, right, tolerance_m=tolerance_m, samples=True,
                               require_full=overlap_m2 is None)
        if overlap_m2 is not None and (type(overlap_m2) not in (int,float)
                or not (0 < overlap_m2 < np.inf or (allow_empty and overlap_m2 == 0))
                or abs(report["area_m2"]-overlap_m2) > 1e-9*overlap_m2):
            raise ValueError(f"check overlap_m2, resolved {report['area_m2']} m²")
        graded = gradient_W_m3K is not None
        if graded != (origin_m is not None):
            raise ValueError("provide gradient_W_m3K and origin_m together")
        if graded:
            grad, origin = np.asarray(gradient_W_m3K,float), np.asarray(origin_m,float)
            if (grad.shape != (3,) or origin.shape != (3,) or
                    not np.isfinite([grad, origin]).all()):
                raise ValueError("need finite xyz gradient_W_m3K and origin_m")
            # h*N_i*N_j is cubic. Reconstruct each clipped subtriangle's
            # affine shapes at its corners and use positive Duffy quadrature.
            inverse = np.linalg.inv(overlap.TRIANGLE_RULE)
            u, wu = np.polynomial.legendre.leggauss(3)
            v, wv = np.polynomial.legendre.leggauss(2)
            r = np.repeat((u+1)/2,2)
            t = np.tile((v+1)/2,3)*(1-r)
            shape = np.column_stack((1-r-t,r,t))
            weights = np.outer(wu,wv).ravel()*(1-r)/2
        columns, values, conductance, area_weights = [], [], [], []
        for sample in report["samples"]:
            nodes = np.r_[ia[sample["a_face"]], ib[sample["b_face"]]]
            jump = np.column_stack((sample["a_shape"], -np.array(sample["b_shape"])))
            if graded:
                corners = inverse @ jump
                h = h_W_m2K + corners[:,:3] @ ((x[nodes[:3]]-origin) @ grad)
                if not np.isfinite(h).all() or min(h) <= 0:
                    raise ValueError("nonpositive or invalid interface conductance on overlap")
                jump = shape @ corners
                area = weights*(3*sample["weight_m2"])
                area_weights.extend(area)
                conductance.extend(area*(shape @ h))
            else:
                conductance.extend([h_W_m2K*sample["weight_m2"]]*3)
            columns.extend([nodes]*len(jump))
            values.extend(jump)
        if not conductance and not (allow_empty and overlap_m2 == 0):
            raise ValueError("empty thermal interface")
        rows = np.repeat(np.arange(len(values)), 6)
        B = coo_matrix((np.ravel(values), (rows, np.ravel(columns))),
                       shape=(len(values), len(x))).tocsr()
        summary = dict(area_m2=report["area_m2"], plane_error_m=report["plane_error_m"],
                       uncovered_a_m2=report["a"]["uncovered_m2"],
                       uncovered_b_m2=report["b"]["uncovered_m2"])
        for key, faces in (("a", ia), ("b", ib)):
            summary[key] = dict(nodes=np.unique(faces).tolist(),
                                covered_fraction=report[key]["covered_fraction"])
        if graded:
            first = summary["a"]["nodes"]
            summary.update(area_weights_m2=area_weights, integrated_W_K=float(sum(conductance)),
                           sample_m=(B[:, first] @ x[first]).tolist(),
                           sample_h_W_m2K=(np.asarray(conductance)/area_weights).tolist())
        return B, np.asarray(conductance), summary

    return [build(**spec) for spec in interfaces]


def _scale(values, count):
    scale = np.ones(count) if values is None else np.asarray(values, float)
    if scale.shape != (count,) or not np.isfinite(scale).all() or np.any(scale < 0):
        raise ValueError("power_scale needs one nonnegative multiplier per interval")
    return scale


def _flux(x, cells, frame, faces, source, inward_W_m2,
          gradient_W_m3=None, origin_m=None):
    """Integrate a signed affine Neumann flux against P1 test functions."""
    if not isinstance(source,str) or not source.strip() or type(inward_W_m2) not in (int,float):
        raise ValueError("surface flux needs source and scalar inward_W_m2")
    _, ids = _patch_reader(x, cells)(faces)
    a,b,c = x[ids].transpose(1,0,2)
    area = np.linalg.norm(np.cross(b-a,c-a),axis=1)/2
    density = np.full(ids.shape, inward_W_m2, dtype=float)
    if (gradient_W_m3 is None) != (origin_m is None):
        raise ValueError("specify both flux gradient_W_m3 and origin_m")
    if gradient_W_m3 is not None:
        grad, origin = np.asarray(gradient_W_m3,float), np.asarray(origin_m,float)
        if grad.shape != (3,) or origin.shape != (3,):
            raise ValueError("flux gradient_W_m3 and origin_m require xyz")
        density += (x[ids]-origin) @ grad
    if not np.isfinite(density).all():
        raise ValueError("nonfinite surface flux")
    loads = np.zeros(len(x))
    np.add.at(loads,ids,area[:,None]*(density+density.sum(axis=1)[:,None])/12)
    total = float(area @ density.mean(axis=1))
    return dict(frame=frame, operation="surface_flux", source=source, total_W=total,
                area_m2=float(area.sum()), nodal_power_W=loads.tolist(),
                power_error_W=float(loads.sum()-total), moment_W_m=(loads @ x).tolist())


def _integrated_surface(x, cells, frame, faces, source, nodal_power_W):
    """Apply signed P1 face loads already integrated against each test function."""
    _, ids = _patch_reader(x, cells)(faces)
    loads = np.asarray(nodal_power_W, float)
    if (not isinstance(source, str) or not source.strip()
            or loads.shape != (len(x),) or not np.isfinite(loads).all()
            or not np.isin(np.flatnonzero(loads), ids).all()):
        raise ValueError("integrated_surface needs source and finite nodal_power_W on the patch")
    return dict(frame=frame, operation="integrated_surface", source=source,
                total_W=float(loads.sum()), nodal_power_W=loads.tolist(),
                moment_W_m=(loads @ x).tolist())


def _project(x, cells, frame, tolerance_m, absorption, triangles):
    if "calculation" in absorption:
        from . import voxel
        if triangles or set(absorption) != {"calculation"}:
            raise ValueError("volume absorption takes calculation alone and empty triangles")
        projection = voxel.solve(absorption["calculation"], frame, x, cells)
    else:
        operation = "footprints" if "cell_edges_m" in absorption else "power"
        projection = transfer.solve(operation=operation, **absorption, mesh_frame=frame,
                                    nodes_m=x, triangles=triangles, tolerance_m=tolerance_m)
    if projection["uncovered_indices"]:
        raise ValueError(f"uncovered power samples {projection['uncovered_indices']}, check transfer")
    for face in triangles:
        if np.count_nonzero(np.isin(cells, face).sum(axis=1)==3) != 1:
            raise ValueError("absorption requires exterior triangles")
    return projection


def solve(structure, absorption, triangles, conductivity_W_mK, fixed_K,
          reference_K, observe, tolerance_m=1e-9, times_s=None, initial_K=None,
          capacity_J_m3K=None, power_scale=None, pose_indices=None, thermal_interfaces=(),
          thermal_baths=(), radiation=(), conductivity_law=None, thermometers=None,
          capacity_law=None, additional_sources=None, cavities=(), snapshot_indices=None,
          flux_jump_count=0, heat_sections=None, isothermal_groups=(), thermal_straps=None, stop_crossings=None, stop_feedback=None,
          stop_windows=None, bonded_nodes=None, report_cost=False):
    """Scalar or tensor conduction with prescribed nodal temperatures."""
    x = np.asarray(structure["nodes_m"], float)
    n = len(x)
    cells = np.asarray(structure["tetrahedra"])
    if type(flux_jump_count) is not int or flux_jump_count < 0:
        raise ValueError("flux_jump_count requires a nonnegative integer")
    k = _conductivity.field(conductivity_W_mK, len(structure["materials"]))
    _conductivity.positive(k)
    if reference_K <= 0:
        raise ValueError("need positive reference_K and conductivity per material")
    if "delta_K" in structure:
        raise ValueError("assembly derives delta_K from absorbed power")
    if absorption is None:
        if triangles or power_scale is not None:
            raise ValueError("omit primary power_scale and use empty triangles without absorption")
        projection = dict(frame=structure["frame"], source="no absorption", total_W=0.,
                          nodal_power_W=[0.]*n)
    else:
        projection = _project(x, cells, structure["frame"], tolerance_m, absorption, triangles)
    extras = {}
    if additional_sources is not None:
        if not isinstance(additional_sources, dict):
            raise ValueError("additional_sources requires named heat sources")
        for name, spec in additional_sources.items():
            if not isinstance(name, str) or not name.strip() or "/" in name or name == "primary":
                raise ValueError("choose a source name without slash, primary is reserved")
            data = dict(spec)
            factors = data.pop("power_scale", None)
            if factors is not None and times_s is None:
                raise ValueError("provide times_s for additional source power_scale")
            if "joule" in data:
                from . import _joule
                if set(data) != {"joule"}:
                    raise ValueError("joule cannot include other sources")
                extra = _joule.project(x, cells, structure, **data["joule"])
            elif "integrated_surface" in data:
                if set(data) != {"integrated_surface"}:
                    raise ValueError("integrated_surface cannot include other sources")
                extra = _integrated_surface(x, cells, structure["frame"], **data["integrated_surface"])
            elif "surface_flux" in data:
                spec_flux = data.pop("surface_flux")
                if data:
                    raise ValueError("surface_flux cannot include absorption or triangles")
                extra = _flux(x, cells, structure["frame"], **spec_flux)
            else:
                extra = _project(x, cells, structure["frame"], tolerance_m, **data)
            if times_s is not None:
                extra["power_scale"] = _scale(factors, len(times_s)-1).tolist()
            extras[name] = extra

    def sources(i, primary):
        load = primary*np.asarray(projection["nodal_power_W"])
        rates = {"primary": primary*projection["total_W"]}
        for name, extra in extras.items():
            factor = extra["power_scale"][i] if times_s is not None else 1.
            load += factor*np.asarray(extra["nodal_power_W"])
            rates[name] = factor*extra["total_W"]
        return load, rates

    law = None
    if conductivity_law is not None:
        law = _conductivity.Law(cells, structure["material_ids"], k, **conductivity_law)
    H, operators, cap = _conduction(x, cells, structure["material_ids"], k, times_s,
                                    capacity_J_m3K, law=law)
    sections = {}
    if heat_sections is not None:
        conduction = H  # retain only bulk conduction, before baths and interfaces
        if not isinstance(heat_sections,dict):
            raise ValueError("heat_sections requires named planes")
        for name, spec in heat_sections.items():
            if not isinstance(name,str) or not name.strip() or "/" in name:
                raise ValueError("choose a heat section name without slash")
            sections[name] = _heat_section.Section(x, cells, **spec)
    patch = _patch_reader(x, cells) if thermal_interfaces or thermal_baths or stop_feedback is not None else None
    interfaces = _interfaces(x, cells, structure["frame"], thermal_interfaces, patch) if thermal_interfaces else []
    radiators = []
    closed = []
    if radiation or cavities:
        # A radiating face may also convect, but cannot face another body here.
        exterior = _patch_reader(x, cells)
        for interface in thermal_interfaces:
            exterior(interface["a"])
            exterior(interface["b"])
        for spec in cavities:
            closed.append(_radiation.cavity(x, exterior, structure["frame"],
                                            intervals=None if times_s is None else len(times_s)-1, **spec))
        for spec in radiation:
            radiators.append(_radiation.boundary(
                x, exterior, 1 if times_s is None else len(times_s)-1, **spec))
    baths, variable_baths = [], []
    for spec in thermal_baths:
        scale = None
        if isinstance(spec["h_W_m2K"], list):
            scale = np.asarray(spec["h_W_m2K"], float)
            if (times_s is None or scale.shape != (len(times_s)-1,)
                    or not np.isfinite(scale).all() or np.any(scale < 0)):
                raise ValueError("h_W_m2K needs one nonnegative value per interval")
            spec = dict(spec, h_W_m2K=1.)
        B, weights, temp, area = _bath(x, patch, 1 if times_s is None else len(times_s)-1, **spec)
        if scale is None:
            H = H + B
        else:
            variable_baths.append((B, scale))
        baths.append((weights, temp, area, scale))

    feedback = None
    if stop_feedback is not None:
        if (times_s is None or radiators or closed or law or capacity_law is not None
                or not isinstance(stop_feedback,dict)):
            raise ValueError("stop_feedback requires transient linear conduction without radiation")
    def bath_load(i):
        return sum(w*t[i] if s is None else w*(t[i]*s[i]) for w, t, _, s in baths)

    def bath_flow(i):
        return [float(w @ (T-t[i]))*(1. if s is None else float(s[i])) for w, t, _, s in baths]

    for B, conductance, _ in interfaces:
        H = H + B.T @ diags(conductance) @ B
    if thermal_straps is not None:
        links_H, strap_rates = _straps(thermal_straps, n)
        H = H + links_H
    schedules = {}
    start_K = {}
    for key, value in fixed_K.items():
        if isinstance(value, list):
            values = np.asarray(value, float)
            if (times_s is None or values.shape != (len(times_s),) or len(values) < 2
                    or not np.isfinite(values).all() or np.any(values <= 0)):
                raise ValueError("fixed_K history requires positive kelvin at every times_s sample")
            start_K[key] = values[0]
            schedules[key] = values
        else:
            start_K[key] = value
    T, free = _boundary(n, start_K)
    controlled = np.array([int(key) for key in schedules], dtype=int)
    prescribed = np.array(list(schedules.values()))
    A = H[free][:,free]
    if type(report_cost) is not bool:
        raise ValueError("report_cost must be boolean")
    operator_nnz = H.nnz
    operator_bytes = H.data.nbytes + H.indices.nbytes + H.indptr.nbytes
    builds = 0
    P = None
    if isothermal_groups:
        if radiators or closed or law or capacity_law is not None:
            raise ValueError("isothermal_groups require linear thermal properties without radiation")
        P = _isothermal(isothermal_groups, free)

    def reduced_factor(matrix, hint):
        if P is None:
            return _sparse.factor(matrix, hint)
        reduced = _sparse.factor(P.T @ matrix @ P, hint)
        return lambda rhs: P @ reduced(P.T @ rhs)

    def residual(load):
        active = load[free] if P is None else P.T @ load[free]
        return float(np.max(abs(active), initial=0.))

    def exchange(load):
        return [dict(nodes=group, into_group_W=load[group].tolist(),
                     balance_W=float(load[group].sum())) for group in isothermal_groups]
    obs = np.asarray(observe)
    if obs.ndim != 1 or obs.dtype.kind not in "iu" or len(np.unique(obs)) != len(obs) or (
            len(obs)<3 or obs.min()<0 or obs.max()>=n):
        raise ValueError("observe requires three or more unique node indices")

    sensors = {}
    if thermometers is not None:
        if not isinstance(thermometers, dict) or not all(
                isinstance(name, str) and name.strip() and "/" not in name for name in thermometers):
            raise ValueError("give thermometers as a mapping of names to sensor patches")
        for name, spec in thermometers.items():
            patch_spec = dict(spec)
            if "readout" in patch_spec:
                if times_s is None or not isinstance(patch_spec.pop("readout"), dict):
                    raise ValueError("thermometer readout requires transient data and a mapping")
            sensors[name] = _thermometer(x, cells, structure["frame"], **patch_spec)

    if any("curve_reference_K" in mat for mat in structure["materials"]):
        from .material_table import _mounted
        structure = dict(structure, materials=[_mounted(m, reference_K) for m in structure["materials"]])

    if bonded_nodes is not None:
        from ._bonded import mechanical_solver
        bonded = mechanical_solver(structure, x, cells, bonded_nodes)
        if any(item is not None for item in (stop_feedback, stop_crossings, stop_windows)):
            raise ValueError("bonded_nodes does not support stops")

    def mechanical(temp):
        fields = (solid.solve(**structure, delta_K=temp-reference_K) if bonded_nodes is None
                  else bonded(temp-reference_K))
        pose = transfer.solve(operation="pose", frame=structure["frame"], source="computed solid",
                              points_m=x[obs], displacement_m=np.array(fields["displacement_m"])[obs])
        return fields, pose

    history = {}
    if times_s is None:
        if any(v is not None for v in (capacity_J_m3K, power_scale, initial_K, pose_indices, snapshot_indices, capacity_law)):
            raise ValueError("provide times_s for transient assembly inputs")
        q, rates = sources(0, 1.)
        iterations = 0
        if (radiators or closed or law) and free.any():
            T[free] = reference_K
            if law:
                law.initialize(T, free)
            iterations = _radiation.advance(radiators, H, T, free, q+bath_load(0), 0, law=law, cavities=closed)
        elif free.any():
            direct = reduced_factor(A, "provide a thermal reference for each connected body")
            T[free] = direct((q + bath_load(0) - H @ T)[free])
        sink = q + bath_load(0) - H @ T
        flows_rad = []
        if radiators or closed:
            load, flows_rad, _ = _radiation.evaluate(radiators, T, 0, cavities=closed)
            sink -= load
        if law:
            law.check(T)
            sink -= law.correction(T, False) @ T
        balance = sink[~free].sum()+sum(bath_flow(0))+sum(flows_rad)-sum(rates.values())
        balance += sum(c.evaluate(T, False)[1].sum() for c in closed if c.bath is not None)
    else:
        times = np.asarray(times_s, float)
        if (times.ndim != 1 or len(times)<2 or not np.isfinite(times).all()
                or times[0] != 0 or np.any(np.diff(times) <= 0)):
            raise ValueError("times_s must start at zero and strictly increase")
        scale = _scale(power_scale, len(times)-1)
        initial = np.asarray(initial_K, float)
        if (initial.shape != (n,) or not np.isfinite(initial).all() or np.any(initial<=0)
                or np.any(initial[~free] != T[~free])):
            raise ValueError("initial_K must be positive per node and match fixed_K")
        if P is not None and any(np.ptp(initial[g]) != 0 for g in isothermal_groups):
            raise ValueError("initial_K must be uniform within each isothermal group")
        if np.any(cap <= 0):
            raise ValueError("every transient node needs positive assembled thermal capacity")
        def selected(request, label):
            selected_ids = [] if request is None else list(request)
            if (any(type(i) is not int or not 0 <= i < len(times) for i in selected_ids)
                    or len(set(selected_ids)) != len(selected_ids)):
                raise ValueError(f"{label} must contain unique time indices")
            return selected_ids

        indices = selected(pose_indices, "pose_indices")
        snapshots = selected(snapshot_indices, "snapshot_indices")
        T[:] = initial
        if law:
            law.check(T)
        storage = None
        if capacity_law is not None:
            storage = _capacity.Law(x, cells, structure["material_ids"], capacity_J_m3K, **capacity_law)
            storage.check(T)
        if stop_feedback is not None:
            from ._stop_feedback import Feedback, IterationLimit, LocalFeedback
            method = LocalFeedback if "slope_W_m2K_Pa" in stop_feedback else Feedback
            feedback = method(structure,reference_K,x,patch,len(times)-1,**stop_feedback)
        reversible = feedback is not None and getattr(feedback, "heat_tol", None) is not None
        if reversible:
            feedback.initialize_heat(T, capacity_J_m3K)
        temperatures = [T.tolist()]
        audit = []
        last_dt = None
        base_operator = H
        for i, (dt, factor) in enumerate(zip(np.diff(times), scale)):
            # Solve increments to avoid subtracting large absolute storage terms.
            previous = T.copy()
            # Dirichlet values enter the end-step conduction and radiation.
            # Retain their original temperatures for the storage ledger.
            if schedules:
                T[controlled] = prescribed[:,i+1]
            q, rates = sources(i, factor)
            if variable_baths and (i == 0 or any(s[i] != s[i-1] for _, s in variable_baths)):
                # Rebuild from the fixed part to avoid drift during repeated on/off cycles.
                H = base_operator
                for B, s in variable_baths:
                    if s[i]:
                        H = H + B*s[i]
                A = H[free][:,free]
                last_dt = None
                builds += 1
                operator_nnz = max(operator_nnz, H.nnz)
                operator_bytes = max(operator_bytes, H.data.nbytes + H.indices.nbytes + H.indptr.nbytes)
            for wall in closed:
                wall.at(i)
            applied = q + bath_load(i)
            iterations = 0
            if feedback:
                try:
                    loss,feedback_row = feedback.advance(i,T,H,A,free,cap,dt,applied,reduced_factor)
                except IterationLimit as failure:
                    # Keep previous accepted diagnostics distinct from this failed trial.
                    failure.previous = [row["stop_feedback"] for row in audit]
                    raise
            elif (radiators or closed or law or storage) and free.any():
                iterations = _radiation.advance(radiators, H, T, free, applied, i, cap/dt, law=law,
                                                capacity=storage, dt=dt, cavities=closed)
            elif free.any():
                if last_dt != dt:
                    direct = reduced_factor(A + diags(cap[free]/dt), "check capacity and step scaling")
                    last_dt = dt
                T[free] += direct((applied - H @ T)[free])
            if not np.isfinite(T).all() or np.any(T <= 0):
                raise ValueError("nonphysical temperature, inspect grid and time steps")
            if storage:
                storage.check(T)
                cap = storage.at((T+previous)/2)
            change = cap*(T-previous)
            sink = applied - H @ T - change/dt
            if reversible:
                sink -= feedback.power
            supplied = sum(rates.values())
            if feedback:
                sink -= loss
            flows = bath_flow(i)
            flows_rad = []
            if radiators or closed:
                load, flows_rad, _ = _radiation.evaluate(radiators, T, i, cavities=closed)
                sink -= load
            if law:
                law.check(T)
                sink -= law.correction(T, False) @ T
            extraction = sink[~free].sum() + sum(flows) + sum(flows_rad)
            transfers = [dt*c.evaluate(T, False)[1] for c in closed]
            external = {str(j): float(transfers[j].sum()) for j, c in enumerate(closed)
                        if c.bath is not None}
            extraction += sum(external.values())/dt
            if feedback:
                extraction += loss.sum()
            balance = extraction + change.sum()/dt - supplied
            if reversible:
                balance += feedback.power.sum()
            audit.append(dict(input_J=float(dt*supplied), stored_J=float(change.sum()),
                              sink_J=float(dt*extraction), imbalance_J=float(-balance*dt),
                              residual_W=residual(sink)))
            if feedback:
                audit[-1]["stop_feedback"] = feedback_row
                if "energy_change" in feedback_row:
                    ledger = feedback_row["energy_change"]
                    ledger["first_law_defect_J"] = float(
                        ledger["internal_J"]-ledger["applied_J"]+dt*(extraction-supplied))
            if thermal_straps is not None:
                audit[-1]["strap_J"] = {name:dt*p for name,p in strap_rates(T).items()}
            if P is not None:
                audit[-1]["isothermal"] = exchange(sink)
            if schedules:
                audit[-1]["thermostat_J"] = (dt*sink[~free]).tolist()
            if extras:
                audit[-1]["source_J"] = {k: float(dt*v) for k,v in rates.items()}
            if radiators:
                audit[-1].update(radiation_J=[float(dt*f) for f in flows_rad],
                                 newton_iterations=iterations)
            if closed:
                audit[-1]["cavity_J"] = [q.tolist() for q in transfers]
            if external:
                audit[-1]["cavity_surroundings_J"] = external
            if law or storage or closed:
                audit[-1]["newton_iterations"] = iterations
            if baths:
                audit[-1]["bath_J"] = [float(dt*f) for f in flows]
            if interfaces:
                audit[-1]["interface_J"] = [float(dt*g @ (B @ T)) for B, g, _ in interfaces]
            temperatures.append(T.tolist())
        if storage:
            cap = storage.at(T)
        history = dict(times_s=times.tolist(), history_K=temperatures, intervals=audit,
                       capacity_J_K=cap.tolist(), power_scale=scale.tolist())
        if feedback and isinstance(feedback, LocalFeedback) and feedback.clip:
            history["stop_surface"] = dict(points_m=x[feedback.ids].tolist(),
                nodes=feedback.ids.tolist(), faces=np.searchsorted(
                    feedback.ids, feedback.stop["faces"]).tolist(),
                background_W_m2K=feedback.base, slope_W_m2K_Pa=feedback.slope,
                stop=feedback.index, frame=structure["frame"])
        elif feedback and isinstance(feedback,LocalFeedback):
            history["stop_samples"] = dict(points_m=(feedback.L@x).tolist(),
                                           area_weights_m2=feedback.weights.tolist(),
                                           stop=feedback.index,frame=structure["frame"])
    if not np.isfinite(T).all() or np.any(T <= 0):
        raise ValueError("nonphysical solution, inspect mesh and temperature limits")
    def heat_flux(temp):
        base = np.array([op @ temp[cell] for op, cell in zip(operators,cells)])
        if law:
            base += law.flux_change(temp)
        return base.tolist()

    def report_sections(temp, flux, links):
        derivative = np.einsum("ijk,ik->ij",law.operators,temp[cells]) if law else None
        operator = conduction + law.correction(temp, False) if law else conduction
        conductive_load = operator @ (temp-temp.mean())
        reports = {name: section.report(temp, flux, derivative, conductive_load)
                   for name,section in sections.items()}
        if P is not None:
            for name, section in sections.items():
                report = reports[name]
                # At t=0 the initial temperatures do not determine constraint powers.
                cut = None
                if links is not None:
                    cut = []
                    for row in links:
                        mask = section.minus[row["nodes"]]
                        cut.append(float(np.sum(np.asarray(row["into_group_W"])[mask]))
                                   if mask.any() and not mask.all() else 0.)
                report["isothermal_cut_W"] = cut
                report["bulk_plus_isothermal_W"] = (
                    None if cut is None else report["nodal_cut_W"]+sum(cut))
        if thermal_straps is not None:
            for name, section in sections.items():
                report = reports[name]
                transfer = strap_rates(temp, section.minus)
                base = report.get("bulk_plus_isothermal_W", report["nodal_cut_W"])
                report["strap_cut_W"] = transfer
                report["bulk_and_links_W"] = None if base is None else base + sum(transfer.values())
        return reports

    flux = heat_flux(T)
    if sections:
        history["heat_sections"] = report_sections(T, flux, exchange(sink) if P is not None else None)
    if flux_jump_count:
        history["flux_jumps"] = _conductivity.jumps(x, cells, T, flux, law, flux_jump_count)
    fields, pose = mechanical(T)
    if times_s is not None:
        poses = {}
        saved = {}
        requested = set(snapshots)
        for i in dict.fromkeys(indices+snapshots):
            state, position = ((fields,pose) if i == len(times)-1 else
                               mechanical(np.asarray(temperatures[i])))
            poses[i] = dict(index=i, time_s=float(times[i]), pose=position)
            if i in requested:
                at_time = flux if i == len(times)-1 else heat_flux(np.asarray(temperatures[i]))
                saved[i] = dict(poses[i], structure=state, flux_W_m2=at_time)
                if sections:
                    saved[i]["heat_sections"] = (history["heat_sections"] if i == len(times)-1 else
                        report_sections(np.asarray(temperatures[i]), at_time,
                                        audit[i-1].get("isothermal") if i else None))
                if flux_jump_count:
                    saved[i]["flux_jumps"] = (history["flux_jumps"] if i == len(times)-1 else
                        _conductivity.jumps(x, cells, np.asarray(temperatures[i]), at_time, law, flux_jump_count))
        history["pose_history"] = [poses[i] for i in indices]
        if snapshot_indices is not None:
            history["snapshots"] = [saved[i] for i in snapshots]
            if structure.get("energy_audit"):
                from ._elastic_energy import intervals
                history["mechanical_intervals"] = intervals(structure,history["snapshots"])
    if report_cost:
        history["operator_cost"] = dict(max_linear_nnz=operator_nnz, max_linear_csr_bytes=operator_bytes,
                                        scheduled_bath_builds=builds)
    if stop_windows is not None:
        from ._area_time import observe as observe_windows
        if "stop_surface" not in history:
            raise ValueError("stop_windows requires transient clipped P1 feedback")
        initial = saved[0]["structure"] if 0 in saved else mechanical(np.asarray(temperatures[0]))[0]
        history["stop_windows"] = observe_windows(stop_windows, history, feedback.stop, initial)
    if stop_crossings is not None:
        from ._crossings import locate
        history["stop_crossings"] = locate(
            stop_crossings,structure,history.get("times_s"),history.get("history_K"),
            history.get("snapshots",[]),lambda temp: solid.solve(**structure,delta_K=temp-reference_K),
            detached=lambda temp: solid.solve(**dict(structure, stops=[]), delta_K=temp-reference_K))
    if thermal_straps is not None:
        history["strap_W"] = strap_rates(T)
    if P is not None:
        history["isothermal"] = exchange(sink)
    if schedules:
        history["thermostat_nodes"] = np.flatnonzero(~free).tolist()
    if extras:
        history.update(additional_projections=extras, source_W=rates, applied_power_W=q.tolist())
    if sensors:
        for name, sensor in sensors.items():
            ids, weights = sensor["indices"], sensor["weights"]
            sensor["temperature_K"] = float(T[ids] @ weights)
            if times_s is not None:
                sensor["history_K"] = (np.asarray(temperatures)[:, ids] @ weights).tolist()
                if "readout" in thermometers[name]:
                    from .thermometer import readout
                    sensor["readout"] = readout(times, sensor["history_K"],
                                                **thermometers[name]["readout"])
        history["thermometers"] = sensors
    if radiators or closed or law or capacity_law is not None:
        history["newton_iterations"] = iterations
    if law:
        history["cell_conductivity_W_mK"] = law.conductivity(T).tolist()
    elif k.ndim == 3:
        history["cell_conductivity_W_mK"] = k[structure["material_ids"]].tolist()
    if closed:
        history["cavities"] = [c.report(T) for c in closed]
    if radiators:
        history["radiation"] = [
            dict(area_m2=area, heat_W=flow, surroundings_K=float(env[-1]))
            for (_, _, env, area), flow in zip(radiators, flows_rad)]
    if baths:
        history["thermal_baths"] = [
            dict(area_m2=area, heat_W=flow, bath_K=float(t[-1]),
                 mean_temperature_K=float(np.average(T, weights=w)))
            for (w, t, area, _), flow in zip(baths, bath_flow(-1))]
    if interfaces:
        history["thermal_interfaces"] = []
        for B, g, summary in interfaces:
            jump = B @ T
            outward = B.T @ (g*jump)
            for key in ("a", "b"):
                side = summary[key]
                side["outward_W"] = outward[side["nodes"]].tolist()
            if "area_weights_m2" in summary:
                summary.update(jump_K=jump.tolist(), sample_W=(g*jump).tolist())
            mean = np.average(jump, weights=summary.get("area_weights_m2", g))
            history["thermal_interfaces"].append(dict(
                summary, heat_W=float(g @ jump), mean_jump_K=float(mean),
                max_jump_K=float(np.max(abs(jump)))))
    return dict(projection=projection, temperature_K=T.tolist(), flux_W_m2=flux,
                sink_W=np.where(free,0,sink).tolist(), residual_W=residual(sink),
                balance_W=float(balance), structure=fields, pose=pose, **history)

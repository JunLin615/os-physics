"""Sparse lumped thermal networks. SI units, heat positive into nodes."""
import numpy as np
from scipy.sparse import bmat, coo_matrix, csr_matrix, diags
from scipy.sparse.linalg import expm_multiply, splu

from ._fluid import Fluid

SIGMA = 5.670374419e-8  # Stefan-Boltzmann constant, W/(m² K⁴)


def _vector(values, n, name):
    a = np.asarray(values, dtype=float)
    if a.shape != (n,) or not n or not np.isfinite(a).all():
        raise ValueError(f"{name} requires {n} finite values, one per node")
    return a


def _grid(times, /, *, shape, spacing_m, k_W_mK=None, materials=None, generation_W_m3=0., faces=None,
          origin_m=(0., 0., 0.), frame="local", capacity_J_m3K=None, contacts=()):
    """Build a Cartesian finite-volume network, indexing x fastest."""
    if len(shape) != 3 or any(type(i) is not int or i < 1 for i in shape):
        raise ValueError("shape requires three positive integers")
    if not isinstance(frame, str) or not frame.strip():
        raise ValueError("frame requires a coordinate system name")
    d = _vector(spacing_m, 3, "spacing_m")
    origin = _vector(origin_m, 3, "origin_m")
    if min(d) <= 0:
        raise ValueError("spacing_m must be positive")
    volume = np.prod(d)
    nx, ny, nz = shape
    n = nx * ny * nz

    def field(values, name):
        return _vector([values] * n if np.isscalar(values) else values, n, name)

    law = None
    if (materials is None) == (k_W_mK is None):
        raise ValueError("choose grid materials or k_W_mK")
    if materials is not None:
        from ._grid_conductivity import GridMaterials
        law = GridMaterials(materials, n, volume, times is not None)
        k = np.ones(n)
    elif isinstance(k_W_mK, dict):
        from ._grid_conductivity import GridConductivity
        law = GridConductivity(k_W_mK)
        k = np.ones(n)
    else:
        k = field(k_W_mK, "k_W_mK")
    if min(k) <= 0:
        raise ValueError("conductivity must be positive")
    cap = None
    if capacity_J_m3K is not None:
        cap = volume * field(capacity_J_m3K, "capacity_J_m3K")
    power = volume * field(generation_W_m3, "generation_W_m3")
    links, baths, surfaces = [], [], []
    cells = np.arange(n).reshape(shape, order="F")
    ijk = np.array(np.unravel_index(np.arange(n), shape, order="F")).T
    centers = origin + (ijk + 0.5) * d
    faces = dict(faces or {})
    interfaces = {}
    contact_data = []
    for i, j, r in contacts:
        if (type(i) is not int or type(j) is not int or not 0 <= i < n or not 0 <= j < n
                or not np.isfinite(r) or r < 0):
            raise ValueError("contacts require valid cell indices and nonnegative m² K/W")
        key = tuple(sorted((i, j)))
        if key in interfaces:
            raise ValueError(f"duplicate contact {key}")
        interfaces[key] = r
    mapped = {"emissivity", "surroundings_K", "absorption", "external_flux"}
    for axis, letter in enumerate("xyz"):
        area = volume / d[axis]
        half_r = d[axis] / (2 * area * k)
        planes = np.moveaxis(cells, axis, 0)
        for i, j in zip(planes[:-1].flat, planes[1:].flat):
            pair = int(i), int(j)
            contact = interfaces.pop(pair, None)
            if contact is not None:
                contact_data.append(dict(nodes=list(pair), link_index=len(links), axis=letter,
                                         center_m=((centers[i]+centers[j])/2).tolist(),
                                         area_m2=float(area), resistance_m2K_W=float(contact),
                                         resistance_K_W=float(contact/area),
                                         half_cell_K_W=[float(half_r[i]), float(half_r[j])]))
            contact = 0. if contact is None else contact/area
            links.append([int(i), int(j), 1 / (half_r[i] + half_r[j] + contact)])
        for side, plane in [("-", planes[0]), ("+", planes[-1])]:
            bc = faces.pop(letter + side, {})
            if not bc:
                continue
            if any(isinstance(bc.get(key), dict) for key in
                   ("temperature_K", "ambient_K", "surroundings_K", "h_W_m2K")):
                raise ValueError("face cooling clocks require split_at_switches=True")
            if (law and set(bc) != {"flux_W_m2"}) or mapped.intersection(bc):
                from ._surface_cooling import SurfaceCooling
                ids = plane.ravel()
                positions = centers[ids].copy()
                positions[:, axis] = origin[axis]+(0 if side == "-" else d[axis]*shape[axis])
                surfaces.append(SurfaceCooling(letter+side, bc, ids, positions, area,
                                               half_r[ids], times, SIGMA, frame, shape, origin, d,
                                               allow_fixed=law is not None))
                continue
            for i in plane.flat:
                if set(bc) == {"flux_W_m2"}:
                    power[i] += area * bc["flux_W_m2"]
                elif set(bc) == {"temperature_K"}:
                    baths.append([int(i), 1 / half_r[i], bc["temperature_K"]])
                elif set(bc) == {"h_W_m2K", "ambient_K"}:
                    h = np.asarray(bc["h_W_m2K"], float)
                    if not np.isfinite(h).all() or np.any(h < 0) or (times is None and not h.any()):
                        raise ValueError("h_W_m2K must be nonnegative and positive at steady state")
                    baths.append([int(i), area*h/(1+half_r[i]*area*h), bc["ambient_K"]])
                else:
                    raise ValueError("choose face flux_W_m2, temperature_K or h_W_m2K with ambient_K")
    if interfaces:
        raise ValueError(f"contacts require face-adjacent cells, check {list(interfaces)}")
    if faces:
        raise ValueError(f"unknown faces {list(faces)}, choose x-, x+, y-, y+, z- or z+")
    geometry = dict(centers_m=centers.tolist(), frame=frame, shape=list(shape),
                    spacing_m=d.tolist(), origin_m=origin.tolist())
    if contact_data:
        geometry["contacts"] = contact_data
    if law:
        law.prepare(geometry, links, surfaces)
    return power, links, baths, cap, geometry, surfaces, law


class _Bar:
    """Integral conductivity law for a source-free, quasi-steady bar."""

    def __init__(self, *, nodes, area_m2, length_m, temperature_K, k_W_mK, source):
        self.i, self.j = nodes
        if not isinstance(source, str) or not source.strip():
            raise ValueError("bar conductivity requires a source")
        self.source = source
        if not np.isfinite([area_m2, length_m]).all() or min(area_m2, length_m) <= 0:
            raise ValueError("bar length_m and area_m2 must be positive")
        n = len(temperature_K)
        self.t = _vector(temperature_K, n, "temperature_K")
        self.k = _vector(k_W_mK, n, "k_W_mK")
        if n < 2 or self.t[0] <= 0 or np.any(np.diff(self.t) <= 0) or min(self.k) <= 0:
            raise ValueError("use increasing positive kelvin and positive conductivity samples")
        self.ratio = area_m2 / length_m

    def flux(self, left, right):
        # Trapezoids on every crossed linear segment are exact.
        lo, hi = sorted((left, right))
        inside = self.t[(self.t > lo) & (self.t < hi)]
        t = np.concatenate(([lo], inside, [hi]))
        k = np.interp(t, self.t, self.k)
        total = np.sum((k[:-1] + k[1:]) * .5 * np.diff(t))
        if left < right:
            return -self.ratio * total, self.ratio * k[0], -self.ratio * k[-1]
        return self.ratio * total, self.ratio * k[-1], -self.ratio * k[0]


def _increments(generator, slope_dt, dt):
    """Return endpoint and interval-mean changes without inverting the generator."""
    # On unit time append a constant and a ramp. Their responses are phi_1
    # and phi_2 applied to the initial slope times dt, also for zero modes.
    magnitude = np.max(np.abs(slope_dt))
    if not magnitude:
        return np.zeros_like(slope_dt), np.zeros_like(slope_dt)
    column = csr_matrix((slope_dt / magnitude)[:, None])
    one = csr_matrix([[1.]])
    augmented = bmat([[generator * dt, column, None],
                      [None, None, one],
                      [None, None, csr_matrix((1, 1))]], format="csr")
    rhs = np.zeros((len(slope_dt) + 2, 2))
    rhs[-2:] = np.eye(2)
    changes = expm_multiply(augmented, rhs)[:-2] * magnitude
    return changes[:, 0], changes[:, 1]


def _enclosure(*, nodes, emissivity, source, area_m2=None, view_factors=None, geometry=None):
    """Eliminate diffuse radiosities once to obtain reciprocal exchange areas."""
    audit = {}
    if geometry is not None:
        from .view_factors import solve as trace
        if area_m2 is not None or view_factors is not None:
            raise ValueError("choose geometry or supplied areas and view factors")
        audit["geometry"] = trace(**geometry)
        area_m2 = audit["geometry"]["area_m2"]
        view_factors = audit["geometry"]["view_factors"]
    n = len(nodes)
    area = _vector(area_m2, n, "area_m2")
    eps = _vector(emissivity, n, "emissivity")
    f = np.asarray(view_factors, float)
    if not isinstance(source, str) or not source.strip():
        raise ValueError("provide enclosure view factor source")
    if min(area) <= 0 or min(eps) <= 0 or max(eps) > 1:
        raise ValueError("positive areas and emissivities in (0,1] required")
    if (f.shape != (n, n) or not np.isfinite(f).all() or np.any(f < 0)
            or np.max(abs(f.sum(axis=1) - 1)) > 1e-12):
        raise ValueError("closed enclosure requires nonnegative view factor rows summing to one")
    af = area[:, None] * f
    if not np.allclose(af, af.T, rtol=1e-12, atol=0):
        raise ValueError("view factors violate area reciprocity")
    # J = eps E + (1-eps) F J. Off-diagonal entries of A eps F dJ/dE
    # describe positive exchange, including paths via reflecting faces.
    matrix = np.eye(n) - (1-eps[:, None]) * f
    try:
        response = np.linalg.solve(matrix, np.diag(eps))
    except np.linalg.LinAlgError as exc:
        raise ValueError("unresolved enclosure reflections") from exc
    if (not np.isfinite(response).all() or np.min(response) < 0
            or np.max(abs(response.sum(axis=1)-1)) > 1e-9):
        raise ValueError("unresolved enclosure reflections, check emissivities and closure")
    exchange = eps[:, None] * (af @ response)
    pairs = [(i, j, float((exchange[i, j]+exchange[j, i])/2))
             for i in range(n) for j in range(i+1, n) if exchange[i, j] > 0]
    return pairs, dict(nodes=nodes, source=source, pairs_m2=pairs, **audit)


def stream(directory, case, *, frame, source, revision, resume=False, budget=None, time_budget_s=None):
    """Commit temperatures and optional path ledgers as each thermal step finishes."""
    from .field_store import Journal
    from .frontier_store import _Clock

    timer = _Clock(time_budget_s)

    if type(resume) is not bool or budget is not None and (type(budget) is not int or budget < 0):
        raise ValueError("give boolean resume and a nonnegative interval budget")
    job = dict(case)
    if (job.pop("kind", "thermal") != "thermal" or job.get("times_s") is None
            or job.get("grid_probes") is not None or "_journal" in job or "_budget" in job or "_batch" in job or "_timer" in job):
        raise ValueError("stream requires a transient thermal case without grid_probes")
    if job.get("grid") and job["grid"].get("frame", "local") != frame:
        raise ValueError("use the thermal grid frame")
    job.pop("metadata", None)
    fields = {"temperature_K":dict(path="temperature_K",unit="K",dtype="float64")}
    journal = Journal(directory,fields,frame=frame,source=source,revision=revision,case=case,resume=resume)
    return timer.report(**_solve(_journal=journal,_budget=budget,_timer=timer,**job))


def solve(*, power_W=None, grid=None, links=(), bars=(), fixed_K=None, convection=(), radiation=(), enclosures=(),
          times_s=None, initial_K=None, capacity_J_K=None, extra_power_W=None, integrator="backward_euler",
          path_energy=False, coolant_streams=(), grid_probes=None, solid_storage=(), generation_history=None,
          split_at_switches=False):
    """Steady balance, backward Euler or linear exponential propagation."""
    return _solve(**locals())


def _solve(*, power_W=None, grid=None, links=(), bars=(), fixed_K=None, convection=(), radiation=(), enclosures=(),
          times_s=None, initial_K=None, capacity_J_K=None, extra_power_W=None, integrator="backward_euler",
          path_energy=False, coolant_streams=(), grid_probes=None, solid_storage=(), generation_history=None,
          split_at_switches=False, _journal=None, _budget=None, _timer=None, _batch=False):
    if type(split_at_switches) is not bool:
        raise ValueError("split_at_switches must be boolean")
    if split_at_switches:
        from ._thermal_switches import Switches
        switches = Switches(times_s, grid, generation_history)
        grid, times_s = switches.grid, switches.times
        extra_power_W = switches.repeat(extra_power_W)
        convection = [(i, switches.repeat(h), switches.repeat(t)) for i, h, t in convection]
        radiation = [(i, e, a, switches.repeat(t)) for i, e, a, t in radiation]
        coolant_streams = [switches.stream(row) for row in coolant_streams]
    if type(path_energy) is not bool or (path_energy and times_s is None):
        raise ValueError("path_energy must be boolean and needs a transient network when enabled")
    if integrator not in ("backward_euler", "exponential", "sparse_exponential"):
        raise ValueError("unknown thermal integrator")
    exponential = integrator != "backward_euler"
    if exponential and times_s is None:
        raise ValueError("exponential propagation requires times_s")
    if not isinstance(solid_storage, (list, tuple)):
        raise ValueError("solid_storage needs a list of solid node groups")
    if solid_storage and (times_s is None or exponential):
        raise ValueError("solid_storage requires a backward_euler transient")
    if grid_probes is not None:
        if grid is None:
            raise ValueError("grid_probes requires a grid")
        series_allowed = (power_W is None and not fixed_K and not solid_storage
                          and not any(len(v) for v in (links, bars, convection, radiation,
                                                       enclosures, coolant_streams)))
    geometry = {}
    surfaces = []
    law = None
    if grid is not None:
        p, edges, baths, cap, geometry, surfaces, law = _grid(times_s, **grid)
        if surfaces or law:
            if exponential:
                raise ValueError("mapped faces, radiation or grid conductivity tables require backward_euler for transients")
            series_allowed = False
        if grid.get("materials") is not None:
            solid_storage = [*law.storage, *solid_storage]
        if power_W is not None:
            p += _vector(power_W, len(p), "power_W")
        power_W = p
        links = [*edges, *links]
        convection = [*baths, *convection]
        if cap is not None:
            if capacity_J_K is not None:
                raise ValueError("choose grid or nodal heat capacities")
            capacity_J_K = cap
    if power_W is None:
        raise ValueError("provide grid or power_W")
    n = len(power_W)
    power = _vector(power_W, n, "power_W")

    def node(i):
        if type(i) is not int or not 0 <= i < n:
            raise ValueError(f"Expected integer node in [0,{n}), got {i!r}")
        return i

    fixed = np.zeros(n, dtype=bool)
    temp = np.full(n, 300.)
    for i, value in (fixed_K or {}).items():
        if isinstance(i, str) and i.isdecimal():
            i = int(i)
        if fixed[node(i)] or not np.isfinite(value) or value <= 0:
            raise ValueError("fixed_K requires unique nodes and positive kelvin")
        fixed[i], temp[i] = True, value
    free = ~fixed

    h = np.zeros(n)
    rad = np.zeros(n)
    ambient = np.zeros(n)
    anchors = set(np.flatnonzero(fixed))
    ambient_K = list(temp[fixed])
    histories = []
    diagonal_histories = []
    baths_by_power = {1: [], 4: []}

    def bath(i, value, scale, exponent):
        temperature = np.asarray(value, float)
        if not np.isfinite(temperature).all() or np.any(temperature <= 0):
            raise ValueError("positive finite bath temperature required")
        if temperature.ndim and (times_s is None or temperature.shape != (len(times_s)-1,)):
            raise ValueError("bath history needs one temperature per interval")
        if path_energy:
            baths_by_power[exponent].append((i, scale, temperature))
        if temperature.ndim == 0 and np.ndim(scale) == 0:
            ambient[i] += scale*float(temperature)**exponent
            ambient_K.append(float(temperature))
        else:
            histories.append((i, scale*temperature**exponent))
        anchors.add(i)

    for i, ha, air in convection:
        ha = np.asarray(ha, float)
        if not np.isfinite(ha).all() or np.any(ha < 0):
            raise ValueError("convection requires finite nonnegative hA")
        if ha.ndim:
            if times_s is None or ha.shape != (len(times_s)-1,):
                raise ValueError("convection needs one hA per interval")
            diagonal_histories.append((node(i), ha))
        else:
            ha = float(ha)
            if times_s is None and not ha:
                raise ValueError("steady convection requires positive hA")
            h[node(i)] += ha
        bath(i, air, ha, 1)
    for i, eps, area, sky in radiation:
        if not np.isfinite([eps, area]).all() or not 0 < eps <= 1 or area <= 0:
            raise ValueError("radiation requires 0 < emissivity <= 1 and positive area")
        rad[node(i)] += eps * area * SIGMA
        bath(i, sky, eps * area * SIGMA, 4)

    if surfaces:
        surface_diagonal = np.zeros(n)
        for surface in surfaces:
            if surface.fixed is not None or surface.radiative or np.any(surface.film):
                anchors.update(surface.nodes)
            if times_s is None:
                if surface.fixed is not None:
                    ambient_K.append(float(surface.fixed))
                if surface.radiative:
                    ambient_K.append(float(surface.sky))
                if surface.film:
                    ambient_K.append(float(surface.air))

    streams = []
    mixers = []
    fluids = []
    fluid_nodes = np.zeros(n, bool)
    lower = np.zeros(n)
    upper = np.full(n, np.inf)
    if law:
        law.bounds(lower, upper)
    transport_histories = []
    upstream, downstream, transport = [], [], []
    for stream in coolant_streams:
        if integrator == "exponential":
            raise ValueError("directed coolant transport requires sparse_exponential or backward_euler")
        ids = [node(i) for i in stream["nodes"]]
        variable = "fluid" in stream
        if variable:
            fluid = Fluid(**stream["fluid"])
        if "feeds" in stream:
            if not variable or "mass_rate_kg_s" in stream or "inlet_K" in stream:
                raise ValueError("feeds require a fluid table and replace mass_rate_kg_s and inlet_K")
            total, mixed, ledger = fluid.mix(stream["feeds"],times_s)
            mixers.append((len(streams),ids,ledger))
            stream = dict(stream,mass_rate_kg_s=total,inlet_K=mixed)
        if variable:
            if exponential or "capacity_rate_W_K" in stream or "mass_rate_kg_s" not in stream:
                raise ValueError("fluid requires backward_euler and mass_rate_kg_s alone")
        elif "mass_rate_kg_s" in stream or "inventory_kg" in stream:
            raise ValueError("coolant mass requires a fluid table")
        rate = np.asarray(stream["mass_rate_kg_s" if variable else "capacity_rate_W_K"], float)
        inlet = np.asarray(stream["inlet_K"], float)
        if (not ids or len(ids) != len(set(ids)) or not np.isfinite(rate).all() or np.any(rate < 0)
                or (times_s is None and (rate.ndim or rate == 0))
                or (rate.ndim and rate.shape != (len(times_s)-1,))
                or not np.isfinite(inlet).all() or np.any(inlet <= 0)
                or (inlet.ndim and (times_s is None or inlet.shape != (len(times_s)-1,)))):
            raise ValueError("coolant needs distinct nodes, nonnegative interval rates (positive steady) and positive inlet K")
        if not isinstance(stream.get("source"), str) or not stream["source"].strip():
            raise ValueError("coolant requires source")
        anchors.update(ids)
        if variable:
            if np.any((inlet < fluid.t[0]) | (inlet > fluid.t[-1])):
                raise ValueError("coolant inlet outside fluid table")
            if times_s is None:
                if "inventory_kg" in stream:
                    raise ValueError("inventory_kg requires times_s")
                mass = np.zeros(len(ids))
                ambient_K.append(float(inlet))
            else:
                mass = _vector(stream.get("inventory_kg"), len(ids), "inventory_kg")
                if np.any(mass <= 0):
                    raise ValueError("positive coolant inventory_kg required")
            fluid_nodes[ids] = True
            lower[ids] = np.maximum(lower[ids], fluid.t[0])
            upper[ids] = np.minimum(upper[ids], fluid.t[-1])
            enthalpy = fluid.enthalpy
            fluids.append((ids, rate, inlet, enthalpy, enthalpy.derivative(), mass))
            streams.append((ids, rate, inlet, enthalpy))
            continue
        streams.append((ids, rate, inlet, None))
        if rate.ndim:
            diagonal_histories.append((ids, rate))
            start = len(transport)
            transport_histories.append((slice(start, start+len(ids)-1), rate))
        else:
            h[ids] += float(rate)
        if inlet.ndim or rate.ndim:
            histories.append((ids[0], rate*inlet))
        else:
            ambient[ids[0]] += float(rate)*float(inlet)
            ambient_K.append(float(inlet))
        upstream.extend(ids[:-1])
        downstream.extend(ids[1:])
        transport.extend([0. if rate.ndim else float(rate)]*(len(ids)-1))
    if fluids:
        visited = set()
        for ids, _, _, enthalpy in streams:
            if enthalpy is not None:
                if visited.intersection(ids):
                    raise ValueError("fluid nodes require a single coolant stream")
                visited.update(ids)
            elif fluid_nodes[ids].any():
                raise ValueError("fluid nodes require a single coolant stream")
    transport = np.asarray(transport, float)

    edges = []
    neighbors = [set() for _ in range(n)]
    for i, j, g, *extra in links:
        # Optional affine conductance G(Tmean) = Gref + slope*(Tmean-Tref).
        slope, ref = extra or (0., 300.)
        if (node(i) == node(j) or not np.isfinite([g, slope, ref]).all()
                or min(g, ref) <= 0):
            raise ValueError("links require distinct nodes, positive conductance and reference K")
        edges.append((i, j, g, slope, ref))
        neighbors[i].add(j)
        neighbors[j].add(i)

    conductors = [_Bar(**bar) for bar in bars]
    for bar in conductors:
        i, j = node(bar.i), node(bar.j)
        if i == j:
            raise ValueError("bar endpoints must differ")
        neighbors[i].add(j)
        neighbors[j].add(i)
        for end in (i, j):
            lower[end] = max(lower[end], bar.t[0])
            upper[end] = min(upper[end], bar.t[-1])
    solids = []
    if solid_storage:
        from ._solid_storage import SolidStorage
        solid_nodes = np.zeros(n, bool)
        solid_change = np.zeros(n)
        solid_capacity = np.zeros(n)
        for spec in solid_storage:
            group = SolidStorage(spec, node)
            ids = group.ids
            if solid_nodes[ids].any() or fluid_nodes[ids].any():
                raise ValueError("only one solid or fluid inventory per node")
            solid_nodes[ids] = True
            lower[ids] = np.maximum(lower[ids], group.t[0])
            upper[ids] = np.minimum(upper[ids], group.t[-1])
            solids.append(group)
        if np.any(lower > upper):
            raise ValueError("solid storage and conductivity tables do not overlap")
    if np.any(lower > upper):
        raise ValueError("bar conductivity intervals do not overlap at shared node")

    exchanges, cavities = [], []
    for cavity in enclosures:
        ids = [node(i) for i in cavity["nodes"]]
        pairs, report = _enclosure(**cavity)
        cavities.append(report)
        for u, v, area in pairs:
            i, j = ids[u], ids[v]
            exchanges.append((i, j, SIGMA * area))
            neighbors[i].add(j)
            neighbors[j].add(i)

    transient = times_s is not None
    if generation_history is not None and not transient:
        raise ValueError("generation_history requires a transient grid")
    if transient:
        times = _vector(times_s, len(times_s), "times_s")
        if len(times) < 2 or times[0] != 0 or np.any(np.diff(times) <= 0):
            raise ValueError("times_s must start at zero and increase strictly")
        cap = (np.zeros(n) if solids and capacity_J_K is None
               else _vector(capacity_J_K, n, "capacity_J_K"))
        initial = _vector(initial_K, n, "initial_K")
        if np.any(cap[fluid_nodes]):
            raise ValueError("use zero capacity_J_K at inventory nodes")
        constant = free & ~fluid_nodes
        if solids:
            if np.any(cap[solid_nodes]):
                raise ValueError("use zero capacity_J_K at solid storage nodes")
            constant &= ~solid_nodes
        if np.any(cap < 0) or np.any(cap[constant] == 0):
            raise ValueError("capacity_J_K must be positive at every free node and nonnegative elsewhere")
        if np.any(initial <= 0) or np.any(initial[fixed] != temp[fixed]):
            raise ValueError("initial_K must be positive and match fixed_K")
        temp[:] = initial
        history = [temp.tolist()] if _journal is None or _batch else None
        steps = np.diff(times)
        energy = []
        if extra_power_W is not None:
            extra = np.asarray(extra_power_W, dtype=float)
            if extra.shape != (len(steps), n) or not np.isfinite(extra).all():
                raise ValueError("extra_power_W requires one finite nodal vector per interval")
        if generation_history is not None:
            from ._generation import generation
            mean, source_reports = generation(generation_history, geometry, times, n)
            extra = mean if extra_power_W is None else extra+mean
            extra_power_W = extra
    else:
        if capacity_J_K is not None or initial_K is not None or extra_power_W is not None:
            raise ValueError("supply times_s for a transient solve")
        stack = list(anchors)
        while stack:
            new = neighbors[stack.pop()] - anchors
            stack.extend(new)
            anchors.update(new)
        if len(anchors) < n:
            raise ValueError(f"add fixed_K or cooling to unanchored nodes {sorted(set(range(n))-anchors)}")
        temp[free] = np.clip(np.mean(ambient_K), lower[free], upper[free])
        cap = np.zeros(n)
        steps = [1.]

    if np.any((temp < lower) | (temp > upper)):
        raise ValueError("initial or fixed temperature outside conductivity range or fluid table"
                         + (" or solid storage table" if solids else ""))

    # Topology and COO indices are shared by all steps and Newton updates.
    left = np.array([e[0] for e in edges] + [b.i for b in conductors] + [e[0] for e in exchanges], dtype=int)
    right = np.array([e[1] for e in edges] + [b.j for b in conductors] + [e[1] for e in exchanges], dtype=int)
    g0, slopes, refs = np.asarray([e[2:] for e in edges], float).reshape(-1, 3).T
    nonlinear = bool(exchanges or conductors or fluids or solids or surfaces or law) or np.any(slopes) or np.any(rad)
    rows = np.concatenate((np.arange(n), left, right, left, right, np.asarray(downstream, int)))
    cols = np.concatenate((np.arange(n), left, left, right, right, np.asarray(upstream, int)))
    if fluids:
        rows = np.concatenate([rows] + [np.asarray(ids[1:], int) for ids, *_ in fluids])
        cols = np.concatenate([cols] + [np.asarray(ids[:-1], int) for ids, *_ in fluids])
        fluid_change = np.zeros(n)
        fluid_diagonal = np.zeros(n)
        fluid_cross = []

    flows = np.empty(len(left))
    a = np.empty_like(flows)
    b = np.empty_like(flows)
    internal = len(edges) + len(conductors)
    regular = slice(0, len(edges))

    def evaluate(t, previous, storage):
        if law:
            law.update(t, left, right, g0)
        loss = h * t + rad * t**4 - ambient
        if surfaces:
            surface_diagonal.fill(0.)
            for surface in surfaces:
                outward, slope = surface.evaluate(t, index)
                loss[surface.nodes] += outward
                surface_diagonal[surface.nodes] += slope
        if downstream:
            np.add.at(loss, downstream, -transport*t[upstream])
        if fluids:
            fluid_cross.clear()
            for ids, rate, inlet, enthalpy, cp, mass in fluids:
                flow = rate[index] if rate.ndim else float(rate)
                start = inlet[index] if inlet.ndim else float(inlet)
                values = enthalpy(np.r_[start, t[ids]])
                loss[ids] += flow*np.diff(values)
                fluid_change[ids] = mass*(values[1:] - enthalpy(previous[ids]))
                slope = cp(t[ids])
                fluid_diagonal[ids] = (mass/dt + flow)*slope
                fluid_cross.append(-flow*slope[:-1])
        residual = loss + storage * (t - previous) - power
        if fluids:
            residual += fluid_change/dt
        if solids:
            for group in solids:
                solid_change[group.ids], solid_capacity[group.ids] = group.evaluate(t, previous)
            residual += solid_change/dt
        ti, tj = t[left[regular]], t[right[regular]]
        g = g0 + slopes * ((ti + tj) / 2 - refs)
        if np.any(g <= 0):
            raise ValueError("nonpositive conductance, check material temperature range")
        flows[regular] = g * (ti - tj)
        derivative = slopes * (ti - tj) / 2
        a[regular], b[regular] = g + derivative, derivative - g
        for idx, bar in enumerate(conductors, start=len(edges)):
            flows[idx], a[idx], b[idx] = bar.flux(t[bar.i], t[bar.j])
        for idx, (i, j, k) in enumerate(exchanges, start=internal):
            x, y = t[i], t[j]
            flows[idx] = k * (x-y) * (x+y) * (x*x+y*y)
            a[idx], b[idx] = 4*k*x**3, -4*k*y**3
        np.add.at(residual, left, flows)
        np.add.at(residual, right, -flows)
        return residual, loss

    def coolant(t, index, duration):
        # Heat picked up from each mixed volume. Sum telescopes to the
        # outlet minus inlet enthalpy rate, multiplied by duration.
        heat = []
        for ids, rate, inlet, enthalpy in streams:
            flow = rate[index] if rate.ndim else float(rate)
            start = inlet[index] if inlet.ndim else float(inlet)
            values = np.r_[start, t[ids]]
            if enthalpy is not None:
                values = enthalpy(values)
            heat.append((duration*flow*np.diff(values)).tolist())
        return heat

    def factorize(t, storage):
        entries = np.concatenate((h + 4 * rad * t**3 + storage, a, -a, b, -b, -transport))
        if surfaces:
            entries[:n] += surface_diagonal
        if solids:
            entries[:n] += solid_capacity/dt
        if fluids:
            entries[:n] += fluid_diagonal
            entries = np.concatenate([entries, *fluid_cross])
        jac = coo_matrix((entries, (rows, cols)), shape=(n, n)).tocsc()
        return splu(jac[:, free][free, :])

    # Keep at most one LU. Only the linear, unchanged-step operator is reusable.
    lu = None
    factored_dt = None
    factorizations = 0
    counts = []
    peak = 0.
    loaded_faces = [s for s in surfaces if s.maps]
    baseline = power
    constant_ambient = ambient.copy()
    constant_h = h.copy()
    first = 0
    if _journal is not None:
        if not _journal.count:
            _journal.append(dict(time_s=0.,temperature_K=temp.tolist()))
        first = _journal.count - 1
        if first > len(steps):
            raise ValueError("thermal journal exceeds the solve clock")
        # Rebuild scalar summaries only. The integrators need one endpoint,
        # and all forcing histories retain their original absolute indices.
        for i in range(first+1):
            row = _journal.read(i)
            if row["time_s"] != times[i]:
                raise ValueError("thermal journal clock changed")
            if i:
                if _batch:
                    history.append(row["temperature_K"])
                    for surface in surfaces:
                        surface.report["interval_end_K"].append(row["face_K"][surface.name])
                else:
                    row["interval"].pop("paths",None)
                energy.append(row["interval"])
                counts.append(row["iterations"])
                # Older journals did not record individual residuals.
                peak = max(peak, row.get("residual_W", 0.))
        # Report the uninterrupted solve's logical factor count. Recreate
        # the numeric factor lazily, never serialize a platform-specific LU.
        if _batch and first:
            factorizations = row["factorizations"]
            factored_dt = row["factored_dt"]
            h[:] = row["diagonal"]
            transport[:] = row["transport"]
        temp[:] = _vector(row["temperature_K"], n, "temperature_K")
        if (np.any(temp <= 0) or np.any(temp < lower) or np.any(temp > upper)
                or np.any(temp[fixed] != initial[fixed])):
            raise ValueError("invalid thermal checkpoint")
        prior_known = not first or row.get("peak_residual_W") is not None
        del row
    for index in range(first, len(steps)):
        if _timer is not None and (_budget == index-first or _timer.expired()):
            break
        dt = steps[index]
        rebuild = index == first
        changed = False
        if diagonal_histories:
            updated = constant_h.copy()
            for i, values in diagonal_histories:
                updated[i] += values[index]
            if not np.array_equal(updated, h):
                h[:] = updated
                lu = None
                factored_dt = None
                changed = True
                rebuild = True
        # Opposing paths may swap directions without changing the diagonal.
        for span, values in transport_histories:
            if np.any(transport[span] != values[index]):
                transport[span] = values[index]
                lu = None
                factored_dt = None
                changed = True
                rebuild = True
        if histories:
            ambient[:] = constant_ambient
            for i, incoming in histories:
                ambient[i] += incoming[index]
        if extra_power_W is not None:
            power = baseline + extra[index]
        elif loaded_faces:
            power = baseline.copy()
        for surface in loaded_faces:
            surface.apply(power, index)
        previous = temp.copy()
        storage = cap / dt
        if exponential:
            if nonlinear:
                raise ValueError("exponential propagation requires constant links and no radiation or bars")
            residual, loss = evaluate(previous, previous, 0.)
            average = previous.copy()
            if free.any():
                if rebuild:
                    entries = np.concatenate((h, a, -a, b, -b, -transport))
                    G = coo_matrix((entries, (rows,cols)), shape=(n,n)).tocsr()[free][:,free]
                if integrator == "sparse_exponential":
                    if rebuild:
                        generator = -diags(1 / cap[free]) @ G
                    end, mean = _increments(generator, -dt * residual[free] / cap[free], dt)
                    temp[free] += end
                    average[free] += mean
                else:
                    if rebuild:
                        scale = 1 / np.sqrt(cap[free])
                        rates, modes = np.linalg.eigh(scale[:,None]*G.toarray()*scale)
                        rates = np.maximum(rates, 0)
                        basis = scale[:,None] * modes
                        factorizations += int(not (_batch and index == first and first and not changed))
                    # Integrate each mode and its interval average from initial slope.
                    x = dt * rates
                    phi = np.divide(-np.expm1(-x), x, out=np.ones_like(x), where=x!=0)
                    small = x < 1e-4
                    psi = np.divide(1-phi, x, out=np.empty_like(x), where=~small)
                    psi[small] = .5 - x[small]/6 + x[small]**2/24
                    slope_dt = -dt * (basis.T @ residual[free])
                    temp[free] += basis @ (phi*slope_dt)
                    average[free] += basis @ (psi*slope_dt)
                if not np.isfinite(temp).all() or np.any(temp <= 0):
                    raise ValueError("invalid temperature during propagation")
            # Interval flux averages give the energy ledger, final rates remain instantaneous.
            ledger, mean_loss = evaluate(average, average, 0.)
            if path_energy:
                transferred = dt*flows
            ledger += storage*(temp-previous)
            error = float(np.max(abs(ledger[free]),initial=0))
            residual, loss = evaluate(temp,temp,0.)
            iteration = 0
        else:
            for iteration in range(60):
                residual, loss = evaluate(temp, previous, storage)
                error = float(np.max(np.abs(residual[free]), initial=0.))
                # A very small heat input may still cause a large temperature
                # change through a highly insulating path. Always apply it once.
                tolerance = 1e-10 * (1 + np.abs(power[free]))
                if error == 0:
                    break
                try:
                    if nonlinear or lu is None or dt != factored_dt:
                        lu = factorize(temp, storage)
                        factorizations += int(nonlinear or factored_dt != dt)
                        factored_dt = dt
                    change = lu.solve(-residual[free])
                except RuntimeError as exc:
                    raise ValueError("singular thermal system, check links and sinks") from exc
                if (iteration and np.all(np.abs(residual[free]) <= tolerance)
                        and np.all(np.abs(change) <= 1e-9)):
                    break
                candidate = temp[free] + change
                if conductors or fluids or solids or law:
                    candidate = np.clip(candidate, lower[free], upper[free])
                    if np.array_equal(candidate, temp[free]) and np.any(change):
                        raise ValueError("thermal solution stalled at conductivity range or fluid table"
                                         + (" or solid storage table" if solids else ""))
                if solids:
                    # A steep cp peak can send successive Newton updates
                    # between opposite table limits. Shorten such steps.
                    trial = temp.copy()
                    for _ in range(20):
                        trial[free] = candidate
                        if np.min(candidate) > 0:
                            test, _ = evaluate(trial, previous, storage)
                            if np.max(abs(test[free])) < error:
                                break
                        candidate = (temp[free]+candidate)/2
                    else:
                        raise ValueError("solid storage iteration stalled, check table range and time step")
                temp[free] = candidate
                if not np.isfinite(temp).all() or np.any(temp <= 0):
                    raise ValueError("invalid temperature during iteration, check loads and material data")
            else:
                raise ValueError("thermal balance did not converge, check scaling and loads")
            ledger, mean_loss = residual, loss
            if path_energy:
                transferred = dt*flows
        for surface in surfaces:
            if not np.isfinite(surface.temperature).all() or np.any(surface.temperature <= 0):
                raise ValueError(f"invalid face temperature on {surface.name}, check imposed flux")
        peak = max(peak, error)
        counts.append(iteration)
        if transient:
            if history is not None:
                history.append(temp.tolist())
            for surface in surfaces:
                surface.report["interval_end_K"].append(surface.temperature.tolist())
            supplied = float(dt * np.sum(power))
            environment = float(dt * np.sum(mean_loss))
            thermostat = float(-dt * np.sum(ledger[fixed]))
            stored = float(cap @ (temp - previous))
            if fluids:
                stored += float(fluid_change.sum())
            if solids:
                stored += float(solid_change.sum())
            energy.append(dict(input_J=supplied, environment_J=environment,
                               sink_J=thermostat, stored_J=stored,
                               imbalance_J=supplied - environment - thermostat - stored))
            if solids:
                energy[-1]["solid_J"] = [float(solid_change[g.ids].sum()) for g in solids]
            if streams:
                energy[-1]["coolant_J"] = coolant(average if exponential else temp, index, dt)
            if mixers:
                energy[-1]["mixers"] = [dict(stream_index=k,**report(index,temp[ids[-1]],dt))
                                        for k,ids,report in mixers]
            if path_energy:
                exported = np.bincount(left, weights=transferred, minlength=n)
                exported = exported - np.bincount(right, weights=transferred, minlength=n)
                supplied_node = dt*power
                removed = dt*mean_loss
                sunk = np.where(fixed, -dt*ledger, 0.)
                change = cap*(temp-previous)
                if fluids:
                    change += fluid_change
                if solids:
                    change += solid_change
                mismatch = supplied_node-exported-removed-sunk-change

                def sample(value):
                    return value[index] if np.ndim(value) else float(value)

                def bath_energy(exponent):
                    t = average if exponential else temp
                    return [float(dt*sample(scale)*(t[i]**exponent-sample(sky)**exponent))
                            for i, scale, sky in baths_by_power[exponent]]

                energy[-1]["paths"] = dict(convection_J=bath_energy(1), radiation_J=bath_energy(4),
                                            convection_nodes=[i for i, *_ in baths_by_power[1]],
                                            radiation_nodes=[i for i, *_ in baths_by_power[4]],
                                            nodes=np.column_stack((left,right)).tolist(),
                                            link_J=transferred[:internal].tolist(),
                                            enclosure_J=transferred[internal:].tolist(),
                                            input_J=supplied_node.tolist(), exported_J=exported.tolist(),
                                            environment_J=removed.tolist(), sink_J=sunk.tolist(),
                                            stored_J=change.tolist(), imbalance_J=mismatch.tolist())

                for surface in surfaces:
                    paths = energy[-1]["paths"]
                    for name, values in surface.loads.items():
                        paths.setdefault(name+"_J", {})[surface.name] = (dt*values).tolist()
                    if surface.fixed is not None:
                        paths.setdefault("fixed_face_J", {})[surface.name] = (dt*surface.prescribed).tolist()
                    for kind in ("convection", "radiation"):
                        if kind == "radiation" and not surface.radiative:
                            continue
                        if kind == "convection" and not np.any(surface.film):
                            continue
                        surface.report[kind+"_start"] = len(paths[kind+"_J"])
                        paths[kind+"_nodes"].extend(surface.nodes.tolist())
                        paths[kind+"_J"].extend((dt*getattr(surface, kind)).tolist())

            if _journal is not None:
                if _batch:
                    faces = {s.name:s.report["interval_end_K"][-1] for s in surfaces}
                    cache = dict(factorizations=factorizations, factored_dt=factored_dt,
                                 diagonal=h.tolist(), transport=transport.tolist(),
                                 final=index+1 == len(steps))
                else:
                    faces = {s.name:s.report["interval_end_K"].pop() for s in surfaces}
                    cache = {}
                _journal.append(dict(time_s=float(times[index+1]),temperature_K=temp.tolist(),
                                     interval=energy[-1],face_K=faces,iterations=iteration,**cache,
                                     residual_W=error,peak_residual_W=peak if prior_known else None))
                if not _batch:
                    energy[-1].pop("paths",None)

    if _journal is not None and (first == len(steps) or len(energy) < len(steps)):
        # No final rate evaluation for a paused or previously finished job.
        return dict(temperature_K=temp.tolist(), journal_steps=_journal.count,
                    times_s=times[:len(energy)+1].tolist(), intervals=energy, iterations=counts,
                    factorizations=factorizations, complete=len(energy)==len(steps),
                    advanced=len(energy)-first, residual_W=peak if prior_known else None)

    result = dict(temperature_K=temp.tolist(), link_W=flows[:internal].tolist(), factorizations=factorizations,
                  sink_W=np.where(fixed, -residual, 0.).tolist(),
                  environment_W=loss.tolist(), residual_W=peak, iterations=counts)
    if transient:
        result.update(integrator=integrator, times_s=times.tolist(), history_K=history, intervals=energy)
    if _journal is not None and not _batch:
        del result["history_K"]
        result.update(journal_steps=_journal.count, complete=True, advanced=len(steps)-first)
        if not prior_known:
            result["residual_W"] = None
        for surface in surfaces:
            del surface.report["interval_end_K"]
    if split_at_switches:
        result["switches"] = switches.summary(result)
    if generation_history is not None:
        result["generation_history"] = source_reports
    if mixers:
        result["mixers"] = [dict(stream_index=k,**report(index,temp[ids[-1]],None))
                            for k,ids,report in mixers]
    if streams:
        result["coolant_W"] = coolant(temp, index, 1.)
    if cavities:
        start = internal
        for cavity in cavities:
            stop = start + len(cavity["pairs_m2"])
            cavity["pair_W"] = flows[start:stop].tolist()
            start = stop
        result["enclosures"] = cavities
    if surfaces:
        result["surface_exchange"] = {surface.name: surface.result() for surface in surfaces}
    if geometry:
        result.update(grid=geometry, power_W=power.tolist())
        if law:
            geometry["conductivity"] = law.summary(temp)
        for contact in geometry.get("contacts", []):
            i, j = contact["nodes"]
            ri, rj = contact["half_cell_K_W"]
            if law:
                axis = "xyz".index(contact["axis"])
                half = ri
                ri, rj = half/law.pair(i, j, temp[[i, j]], axis)
                contact["half_cell_K_W"] = [float(ri), float(rj)]
            rate = flows[contact["link_index"]]
            contact.update(flow_W=float(rate), jump_K=float(rate*contact["resistance_K_W"]),
                           face_K=[float(temp[i]-ri*rate), float(temp[j]+rj*rate)])
            if transient and history is not None:
                endpoints = np.array([[row[i], row[j]] for row in history[1:]])
                if law:
                    ri, rj = (half/law.pair(i, j, endpoints, axis)).T
                q = (endpoints[:, 0]-endpoints[:, 1])/(ri+rj+contact["resistance_K_W"])
                contact.update(interval_end_W=q.tolist(),
                               interval_end_jump_K=(q*contact["resistance_K_W"]).tolist(),
                               interval_end_face_K=(endpoints+q[:, None]*np.array([-ri, rj]).T).tolist())
        if grid_probes is not None:
            from ._grid_probes import observe
            result["grid_probes"] = observe(grid, result, grid_probes, series_allowed, extra_power_W)
    if conductors or geometry:
        result["link_nodes"] = ([[i, j] for i, j, *_ in edges]
                                + [[bar.i, bar.j] for bar in conductors])
    if solids:
        result["solid_storage"] = [g.summary for g in solids]
    if conductors:
        result["bar_sources"] = [bar.source for bar in conductors]
    return result

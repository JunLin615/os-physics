"""Cartesian solid bodies, nonmatching thermal joints and pressure-driven cooling."""
import numpy as np

from . import lens_cooling, thermal


class _Body:
    def __init__(self, frame, times, start, *, grid, initial_K, fluid_cells=()):
        if grid.get("frame", frame) != frame or grid.get("faces"):
            raise ValueError("use a common frame and define surface loads separately")
        self.power, edges, _, cap, geometry, _, law = thermal._grid(
            times, **dict(grid, frame=frame))
        n = len(self.power)
        self.initial = thermal._vector(initial_K, n, "initial_K")
        self.start, self.cells = start, slice(start, start+n)
        self.geometry = geometry
        self.spacing = np.array(geometry["spacing_m"])
        self.origin = np.array(geometry["origin_m"])
        self.shape = np.array(geometry["shape"])
        self.law = law
        self.storage = [dict(s, nodes=[i+start for i in s["nodes"]])
                        for s in getattr(law, "storage", ())]
        self.capacity = np.zeros(n) if cap is None else cap
        self.edges = np.array(edges, float).reshape(-1, 3)
        self.i, self.j = self.edges[:, :2].astype(int).T
        self.g = self.edges[:, 2]
        self.fraction = np.ones_like(self.g)
        if law is None:
            self.k = np.broadcast_to(grid["k_W_mK"], (3, n))
        else:
            self.low, self.high = np.empty(n), np.empty(n)
            law.bounds(self.low, self.high)
            geometry["conductivity"] = law.report

        self.active = np.ones(n, bool)
        self.groups = []
        self.owner = np.full(n, -1)
        for group in fluid_cells:
            if (set(group) != {"cells", "node", "h_W_m2K", "k_W_mK"} or not group["cells"]
                    or any(type(group[key]) not in (float, int) or not 0 < group[key] < np.inf
                           for key in ("h_W_m2K", "k_W_mK"))):
                raise ValueError("give fluid cells, node and positive film coefficient and conductivity")
            for i in group["cells"]:
                if type(i) is not int or not 0 <= i < n or not self.active[i]:
                    raise ValueError("give distinct valid fluid cells")
                xyz = np.asarray(np.unravel_index(i, self.shape, order="F"))
                if np.any((xyz == 0) | (xyz == self.shape-1)):
                    raise ValueError("fluid cells must lie strictly inside their body")
                self.active[i] = False
                self.owner[i] = len(self.groups)
            self.groups.append(group)
        self.nodes = np.cumsum(self.active)-1+start
        self.internal = self.active[self.i] & self.active[self.j]
        if self.groups:
            self.cells = slice(start, start+int(self.active.sum()))
            indices = np.cumsum(self.internal)-1
            for contact in geometry.get("contacts", ()):
                link = contact["link_index"]
                if not self.internal[link]:
                    raise ValueError("solid contacts cannot intersect fluid cells")
                contact["link_index"] = int(indices[link])
            self.storage = []
            for storage in getattr(law, "storage", ()):
                ids = [int(self.nodes[i]) for i in storage["nodes"] if self.active[i]]
                if ids:
                    self.storage.append(dict(storage, nodes=ids))

    def channel(self, name, fluid, links):
        """Return wall pieces grouped by liquid region and add liquid diffusion."""
        wall = [[] for _ in self.groups]
        for index, group in enumerate(self.groups):
            self.nodes[group["cells"]] = fluid(group["node"])
        volume = float(np.prod(self.spacing))
        liquid_links = []
        for edge in np.flatnonzero(~self.internal):
            i, j = int(self.i[edge]), int(self.j[edge])
            # Each grid edge has one nonzero coordinate difference.
            coordinates = np.unravel_index([i, j], self.shape, order="F")
            axis = next(k for k, pair in enumerate(coordinates) if pair[0] != pair[1])
            area = float(volume/self.spacing[axis])
            if self.active[i] or self.active[j]:
                solid, liquid = (i, j) if self.active[i] else (j, i)
                wall[self.owner[liquid]].append((solid, liquid, axis, area))
            elif self.nodes[i] != self.nodes[j]:
                r = sum(.5*self.spacing[axis]/self.groups[self.owner[u]]["k_W_mK"] for u in (i, j))
                liquid_links.append(dict(cells=[i, j], link_index=len(links),
                                         area_m2=area, conductance_W_K=float(area/r)))
                links.append([int(self.nodes[i]), int(self.nodes[j]), float(area/r)])
        self.geometry.update(cell_nodes=self.nodes.tolist(), fluid_links=liquid_links,
                             removed_m3=volume*int(sum(~self.active)))
        for idx, pieces in enumerate(wall):
            group = self.groups[idx]
            yield dict(kind="fluid_cells", body=name, index=idx, node=group["node"],
                       volume_m3=volume*len(group["cells"]),
                       wall_cells=[[i, j] for i, j, _, _ in pieces]), group, pieces

    def update(self, state):
        temp = state[self.cells]
        if not self.active.all():
            # Keep full grid indexing internally for table-law edge blocks.
            temp = self.initial.copy()
            temp[self.active] = state[self.cells]
        if self.law is not None:
            if np.any(self.active & ((temp < self.low) | (temp > self.high))):
                raise ValueError("solid temperature outside conductivity table")
            self.law.update(temp, self.i, self.j, self.g)
            self.k = np.array([self.law(temp, axis) for axis in range(3)])
        return [[int(self.nodes[i]), int(self.nodes[j]), float(g)]
                for i, j, g, keep in zip(self.i, self.j, self.g*self.fraction, self.internal)
                if keep]

    def face(self, side):
        if side not in ("x-", "x+", "y-", "y+", "z-", "z+"):
            raise ValueError("give a Cartesian face such as z+")
        axis = "xyz".index(side[0])
        upper = side[1] == "+"
        plane = self.origin[axis]+upper*self.spacing[axis]*self.shape[axis]
        ids = np.arange(len(self.initial)).reshape(self.shape, order="F")
        cells = np.take(ids, -1 if upper else 0, axis=axis).ravel()
        ij = np.delete(np.array(np.unravel_index(cells, self.shape, order="F")).T,
                       axis, axis=1)
        d = np.delete(self.spacing, axis)
        origin = np.delete(self.origin, axis)
        return axis, plane, cells, origin+ij*d, origin+(ij+1)*d

    def half(self, axis, i):
        return self.spacing[axis]/(2*self.k[axis, i])


def _triangle(body, vertices_m, *, centroids=False, outward=False, inward=False, bounded=False):
    """Clip in barycentric coordinates. Twice parameter area is the power fraction."""
    from ._halfplane import clip

    points = np.asarray(vertices_m, float)
    if points.shape != (3, 3) or not np.isfinite(points).all():
        raise ValueError("give three finite xyz vertices per heat triangle")
    edges = points[1:]-points[0]
    area = np.linalg.norm(np.cross(*edges))*.5
    if not 0 < area < np.inf:
        raise ValueError("give a nondegenerate heat triangle")
    parts = [((), [(0.,0.), (1.,0.), (0.,1.)])]
    for axis, n in enumerate(body.shape):
        planes = body.origin[axis]+np.arange(n+1)*body.spacing[axis]
        xyz = points[:, axis]
        if xyz.min() < planes[0] or xyz.max() > planes[-1]:
            raise ValueError("heat triangle must be covered by its body")
        # Assign a sheet exactly on an interior grid plane to the positive side.
        first, last = planes[1:-1].searchsorted([xyz.min(), xyz.max()], side="right")
        # In a segmented shell a zero-width strip at an upper grid plane
        # cannot transfer heat to the next (possibly dry) liquid cell.
        if bounded and np.ptp(xyz)>0:
            last = planes[1:-1].searchsorted(xyz.max(),side="left")
        if ((outward or inward) and np.ptp(xyz) == 0
                and np.cross(*edges)[axis]*(-1 if inward else 1) < 0):
            first = last = planes[1:-1].searchsorted(xyz[0], side="left")
        d, e = edges[:, axis]
        pieces = []
        for index, polygon in parts:
            for i in range(first, last+1):
                if not polygon:
                    break
                if i == last:
                    piece = polygon
                else:
                    a = planes[i+1]-xyz[0]
                    piece = clip(polygon, a, -d, -e)
                    polygon = clip(polygon, -a, d, e)
                if len(piece) >= 3:
                    pieces.append((index+(i,), piece))
        parts = pieces
    shares = []
    centers = []
    for index, p in parts:
        x, y = p[0]
        fraction = sum((u-x)*(t-y)-(v-y)*(s-x)
                       for (u,v),(s,t) in zip(p[1:],p[2:]))
        if fraction > 0:
            if centroids:
                bary = sum(((u-x)*(t-y)-(v-y)*(s-x))*np.array([x+u+s,y+v+t])
                           for (u,v),(s,t) in zip(p[1:],p[2:]))/(3*fraction)
                centers.append(points[0,0]+bary@edges[:,0])
            shares.append((np.ravel_multi_index(index,body.shape,order="F"), fraction))
    if not np.isclose(sum(f for _,f in shares), 1., rtol=1e-12, atol=0.):
        raise ValueError("unresolved heat triangle clipping")
    cells, weights = map(np.asarray,zip(*shares))
    if centroids:
        return cells, area*weights, centers
    return cells, area*weights


def _surface(body, side, window=None):
    axis, _, cells, lo, hi = body.face(side)
    if window is None:
        window = [lo.min(axis=0), hi.max(axis=0)]
    w = np.asarray(window, float)
    if w.shape != (2, 2) or not np.isfinite(w).all() or np.any(w[1] <= w[0]):
        raise ValueError("give window_m as two ordered corners")
    areas = np.prod(np.maximum(0., np.minimum(hi, w[1])-np.maximum(lo, w[0])), axis=1)
    total = np.prod(w[1]-w[0])
    if not areas.any() or not np.isclose(areas.sum(), total, atol=0., rtol=1e-12):
        raise ValueError("surface window must be covered by the solid")
    return axis, cells[areas > 0], areas[areas > 0], w


def solve(bodies, network, cooling, jackets, *, frame, interfaces=(), heaters=(), audit_m=None,
          subtract_jackets=False, shell_segments=None,
          tolerance_K=1e-9, max_iterations=50, relaxation=1.):
    """Return joint cell and fluid temperatures in one frame on the union clock."""
    return _solve(**locals())


def stream(directory, case, *, source, revision, resume=False, budget=None, time_budget_s=None):
    """Commit a checked endpoint at each completed interval of the union clock."""
    from inspect import signature
    from .field_store import Journal
    from .frontier_store import _Clock

    timer = _Clock(time_budget_s)
    signature(solve).bind(**case)
    if type(resume) is not bool or budget is not None and (type(budget) is not int or budget < 0):
        raise ValueError("give boolean resume and nonnegative interval budget")
    fields = {"temperature_K": dict(path="temperature_K", unit="K", dtype="float64")}
    journal = Journal(directory, fields, frame=case["frame"], source=source, revision=revision,
                      case=dict(analysis="solid_loop", inputs=case), resume=resume)
    return timer.report(**_solve(**case, journal=journal, budget=budget, timer=timer))


def lined_cycle(line, *, bodies, frame, jackets, shell_segments, audit_m,
                interfaces=(), heaters=()):
    """Compile one segmented jacket with a finite liner for line_cycle.solve."""
    count = len(line["wall_K"])
    network = dict(times_s=[0., *np.cumsum([c["duration_s"] for c in line["commands"]]).tolist()],
                   capacity_J_K=[None]*count, initial_K=line["wall_K"])
    cooling = dict(branches=[dict(nodes=list(range(count)))],
                   heat_capacity_J_m3K=line["heat_capacity_J_m3K"])
    if len(shell_segments)!=1 or "segments" in line or "solid" in line:
        raise ValueError("compile one shell into a line without preassigned segments or solid")
    return _solve(bodies, network, cooling, jackets, frame=frame, interfaces=interfaces,
                  heaters=heaters, audit_m=audit_m, subtract_jackets="shell",
                  shell_segments=shell_segments, line=line)


def _solve(bodies, network, cooling, jackets, *, frame, interfaces=(), heaters=(), audit_m=None,
           subtract_jackets=False, shell_segments=None,
           tolerance_K=1e-9, max_iterations=50, relaxation=1., journal=None, budget=None, timer=None, line=None):
    if (not bodies or not 0 < tolerance_K < np.inf or not 0 < relaxation <= 1
            or type(max_iterations) is not int or max_iterations < 1):
        raise ValueError("give bodies and positive iteration controls, relaxation <= 1")
    if set(network) - {"times_s", "initial_K", "capacity_J_K", "power_W", "links"}:
        raise ValueError("give only fluid times, initial temperatures, capacities, powers and links")
    times = network["times_s"]
    solids = {}
    offset = 0
    for name, spec in sorted(bodies.items()):
        if not isinstance(name, str) or not name.strip():
            raise ValueError("name each solid")
        body = _Body(frame, times, offset, **spec)
        for other in solids.values():
            low = np.maximum(other.origin, body.origin)
            high = np.minimum(other.origin+other.spacing*other.shape,
                              body.origin+body.spacing*body.shape)
            if np.all(low < high):
                raise ValueError("solid interiors must be disjoint")
        solids[name] = body
        offset = body.cells.stop
    shell = subtract_jackets == "shell"
    if (not shell and type(subtract_jackets) is not bool) or (subtract_jackets and audit_m is None):
        raise ValueError("subtract_jackets requires an audit_m tolerance")
    if audit_m is not None:
        from .jacket_audit import audit
        report = audit(solids,jackets,_triangle,audit_m,subtract_jackets)
        if subtract_jackets and (not report or any(h.get("body") in report for h in heaters)):
            raise ValueError("give triangular jackets without embedded heaters on cut bodies")
    if shell:
        # Pack surviving degrees of freedom before numbering any fluid paths.
        offset = 0
        for name, body in solids.items():
            shift = offset-body.start
            for storage in body.storage:
                storage["nodes"] = [i+shift for i in storage["nodes"]]
            body.start = offset
            body.nodes = np.cumsum(body.active)-1+offset
            offset += int(body.active.sum())
            body.cells = slice(body.start, offset)
            if name in report:
                body.nodes[~body.active] = -1
                body.geometry["cell_nodes"] = [int(i) if i >= 0 else None for i in body.nodes]
    owners,stations = {},{}
    capacities = network["capacity_J_K"]
    if shell_segments is not None:
        if not shell:
            raise ValueError("use shell_segments with subtract_jackets='shell'")
        from . import _shell_segments
        owners,stations,capacities = _shell_segments.allocate(
            solids,report,shell_segments,cooling,network)
    m = len(network["initial_K"])

    def fluid(i):
        if type(i) is not int or not 0 <= i < m:
            raise ValueError("use local fluid indices")
        return offset+i

    branches = [dict(b, nodes=[fluid(i) for i in b["nodes"]]) for b in cooling["branches"]]
    tanks = {k: fluid(i) for k, i in (cooling.get("return_nodes") or {}).items()}
    circuit = dict(cooling, branches=branches, return_nodes=tanks)
    links = [[fluid(i), fluid(j), g] for i, j, g in network.get("links", ())]
    extra = np.zeros((len(times)-1, offset+m))
    sources, patches, mapping = [], [], []

    def get(face):
        name, side = face
        if name not in solids:
            raise ValueError(f"unknown body {name}")
        return solids[name], side

    occupied = {}

    def reserve(face, window):
        zones = occupied.setdefault(tuple(face), [])
        for lo, hi in zones:
            if np.all(np.minimum(hi, window[1]) > np.maximum(lo, window[0])):
                raise ValueError("overlapping jacket or interface coverage")
        zones.append(window)

    def heater(power_W, face=None, window_m=None, body=None, vertices_m=None):
        if vertices_m is None and body is None:
            a, side = get(face)
            _, cells, areas, _ = _surface(a, side, window_m)
            location = dict(face=face)
        else:
            if body not in solids or face is not None or window_m is not None:
                raise ValueError("give body and vertices_m instead of a rectangular face")
            a = solids[body]
            if a.groups:
                raise ValueError("no embedded sheets on bodies with fluid cells")
            cells, areas = _triangle(a, vertices_m)
            location = dict(body=body, vertices_m=vertices_m)
        watts = thermal._vector(power_W, len(times)-1, "heater power_W")
        applied = watts[:, None]*(areas/areas.sum())
        extra[:, a.nodes[cells]] += applied
        sources.append(dict(**location, nodes=(a.nodes[cells]).tolist(), area_m2=areas.tolist(),
                            applied_W=applied.tolist(), error_W=(applied.sum(axis=1)-watts).tolist()))

    def add(a, axis, i, j, area, r, b=None):
        if not np.isfinite(r) or r < 0 or area <= 0:
            raise ValueError("give nonnegative area resistance and positive area")
        patches.append((a, axis, int(i), int(j), float(area), r, b))

    def jacket(h_W_m2K, node=None, face=None, window_m=None, body=None, vertices_m=None):
        if not 0 < h_W_m2K < np.inf:
            raise ValueError("give positive jacket film coefficient")
        if body is not None or vertices_m is not None:
            if body not in solids or face is not None or window_m is not None:
                raise ValueError("give body and vertices_m for an embedded jacket sheet")
            a = solids[body]
            if a.groups:
                raise ValueError("no embedded sheets on bodies with fluid cells")
            cells, areas = _triangle(a, vertices_m, outward=shell,bounded=body in owners)
            if np.any(~a.active[cells]):
                raise ValueError("unresolved shell area on an empty cell")
            # Effective cell-to-fluid h already includes any conduction to the sheet.
            if body in owners:
                if node is not None:
                    raise ValueError("omit jacket node when assigning liquid segments")
                inner,weights = _triangle(a,vertices_m,inward=True,bounded=True)
                if not np.array_equal(weights,areas):
                    raise ValueError("inconsistent liquid and solid wall clipping")
                for i,j,area in zip(cells,inner,areas):
                    if j not in owners[body]:
                        raise ValueError("unresolved liquid wall, refine the shell grid")
                    station = owners[body][j]
                    stations[station]["wall_m2"] += float(area)
                    add(a,None,i,fluid(station),area,1/h_W_m2K)
            else:
                for i, area in zip(cells, areas):
                    add(a, None, i, fluid(node), area, 1/h_W_m2K)
            return
        a, side = get(face)
        axis, cells, areas, window = _surface(a, side, window_m)
        reserve(face, window)
        for i, area in zip(cells, areas):
            add(a, axis, i, fluid(node), area, 1/h_W_m2K)

    def joint(face_a, face_b, resistance_m2K_W):
        a, sa = get(face_a)
        b, sb = get(face_b)
        axis, plane, cells, lo, hi = a.face(sa)
        other, level, peers, lower, upper = b.face(sb)
        if a is b or axis != other or sa == sb or plane != level:
            raise ValueError("use opposing coincident faces on different bodies")
        window = [np.maximum(lo.min(axis=0), lower.min(axis=0)),
                  np.minimum(hi.max(axis=0), upper.max(axis=0))]
        reserve(face_a, window)
        reserve(face_b, window)
        for i, l, h in zip(cells, lo, hi):
            areas = np.prod(np.maximum(0., np.minimum(h, upper)-np.maximum(l, lower)), axis=1)
            for k in np.flatnonzero(areas):
                add(a, axis, i, peers[k], areas[k], resistance_m2K_W, b)

    for entry in heaters:
        heater(**entry)
    for kind, build, entries in (("interface", joint, interfaces), ("jacket", jacket, jackets)):
        for index, entry in enumerate(entries):
            start = len(patches)
            build(**entry)
            if start == len(patches):
                raise ValueError("no common area for thermal path")
            mapping.append(dict(kind=kind, index=index, area_m2=sum(x[4] for x in patches[start:]),
                                patch_range=[start, len(patches)]))

    for name, body in solids.items():
        if body.groups:
            for info, group, pieces in body.channel(name, fluid, links):
                start = len(patches)
                for i, j, axis, area in pieces:
                    add(body, axis, i, int(body.nodes[j]), area, 1/group["h_W_m2K"])
                mapping.append(dict(info, patch_range=[start, len(patches)],
                                    area_m2=sum(p[3] for p in pieces)))

    def vector(key, tail):
        return np.concatenate([*(getattr(b, key)[b.active] for b in solids.values()), tail]).tolist()

    case = dict(initial_K=vector("initial", network["initial_K"]),
                capacity_J_K=vector("capacity", thermal._vector(capacities, m, "capacity_J_K")),
                power_W=vector("power", thermal._vector(network.get("power_W", np.zeros(m)), m, "power_W")),
                extra_power_W=extra.tolist(), times_s=times, path_energy=True,
                solid_storage=[s for b in solids.values() for s in b.storage])

    if line is not None:
        if (set(stations)!=set(range(m)) or set(report)!=set(shell_segments)
                or any(a.law is not None or a.groups for a in solids.values())):
            raise ValueError("use constant solid properties and fully segmented shells")
        edges = []
        for a in solids.values():
            edges.extend(a.update(case["initial_K"]))
        for a, axis, i, j, area, r, b in patches:
            if b is not None:
                r += a.half(axis,i)+b.half(axis,j)
            edges.append([int(a.nodes[i]), int(b.nodes[j]) if b else j, float(area/r)])
        graph = dict(frame=frame, initial_K=case["initial_K"][:offset],
                     capacity_J_K=case["capacity_J_K"][:offset], links=edges,
                     power_W=(extra[:,:offset]+case["power_W"][:offset]).tolist(),
                     bodies={name:dict(a.geometry,offset=a.start) for name,a in solids.items()},
                     jacket_audit=report)
        return dict(line,segments=[stations[i] for i in range(m)],
                    continuous_wet=True,solid=graph)

    def advance(trial, power, auxiliary_offset, **selected):
        guess = np.array(trial["initial_K"], float)
        residuals = []
        for _ in range(max_iterations):
            edges = links.copy()
            for body in solids.values():
                edges.extend(body.update(guess))
            first = len(edges)
            for a, axis, i, j, area, r, b in patches:
                resistance = r if axis is None else r+a.half(axis, i)
                if b is not None:
                    resistance += b.half(axis, j)
                edges.append([int(a.nodes[i]), j if b is None else int(b.nodes[j]), float(area/resistance)])
            heat, flow = lens_cooling.solve(dict(trial, links=edges), power, auxiliary_offset, **selected)
            actual = np.asarray(heat["temperature_K"])
            mismatch = float(np.max(abs(actual[:offset]-guess[:offset])))
            residuals.append(mismatch)
            if mismatch <= tolerance_K:
                for body in solids.values():
                    body.update(actual)
                rates = heat["link_W"][first:]
                heat.update(solid_residuals_K=residuals, patch_start=first, patch_W=rates,
                            surface_W=[sum(rates[slice(*p["patch_range"])]) for p in mapping])
                if stations:
                    _shell_segments.balances(flow,stations,offset,trial["initial_K"],heat,
                                             trial["times_s"][1],patches)
                return heat, flow
            guess += relaxation*(actual-guess)
        raise ValueError(f"solid conductivity iteration unresolved, mismatch {mismatch} K")

    out = lens_cooling._loop(case, circuit, offset, frame=frame, advance=advance,
                             journal=journal, budget=budget, timer=timer)
    out.update(bodies={k: dict(b.geometry, offset=b.start, temperature_K=[out["temperature_K"][i] if i >= 0 else None for i in b.nodes])
                       for k, b in solids.items()}, auxiliary_offset=offset, heaters=sources,
               surfaces=mapping, patch_nodes=[[int(p[0].nodes[p[2]]), p[3] if p[6] is None else int(p[6].nodes[p[3]])]
                                             for p in patches], patch_area_m2=[p[4] for p in patches])
    if audit_m is not None:
        out["jacket_audit"] = report
    return out


def example():
    """Synthetic two-material plate on a nonmatching cooled base."""
    def material(i, k):
        return dict(nodes=[i], density_kg_m3=2000,
                    k_W_mK=dict(source="synthetic", csv_text=f"T_K,k_W_mK\n290,{k}\n310,{2*k}"),
                    cp_J_kgK=dict(source="synthetic", csv_text="T_K,cp_J_kgK\n290,400\n310,600"))

    plate = dict(initial_K=[300]*2, grid=dict(
        shape=[2, 1, 1], spacing_m=[.015, .01, .01], origin_m=[0, 0, .01],
        materials={"left": material(0, 5), "right": material(1, 15)}))
    base = dict(initial_K=[300]*3, grid=dict(
        shape=[3, 1, 1], spacing_m=[.01]*3, k_W_mK=10, capacity_J_m3K=1e6))
    return dict(frame="bench", bodies=dict(plate=plate, base=base),
                network=dict(times_s=[0, 1, 2], initial_K=[300], capacity_J_K=[1]),
                cooling=dict(ports=dict(inlet=dict(pressure_Pa=[1000, 0], temperature_K=300),
                                        outlet=dict(pressure_Pa=[0, 1000], temperature_K=299)),
                             branches=[dict(a="inlet", b="outlet", nodes=[0], resistance_Pa_s_m3=4e9)],
                             flow_times_s=[0, .5, 2], heat_capacity_J_m3K=4e6,
                             source="synthetic", tolerance_K=1e-10),
                heaters=[dict(face=["plate", "z+"], window_m=[[.005, 0], [.02, .01]], power_W=[3, 0])],
                interfaces=[dict(face_a=["plate", "z-"], face_b=["base", "z+"], resistance_m2K_W=.001)],
                jackets=[dict(face=["base", "z-"], node=0, h_W_m2K=2000)])

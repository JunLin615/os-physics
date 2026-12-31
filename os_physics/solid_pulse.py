"""Piecewise drives and constraints on thermally evolving P1 assemblies."""

from copy import deepcopy
import hashlib
import json

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix, diags, issparse
from scipy.sparse.linalg import eigsh, splu, norm as sparse_norm

from . import _sparse, _pulse_faces

from . import solid, solid_modes, _pulse_preload
from ._pulse_preload import from_mount as from_mount
from .frame import _array, _indices
from .hot_modes import _complex, _law


def shear_basis(normals):
    """Two tangent rows per unit normal, in fixed paired sample order."""
    n = np.asarray(normals, float)
    if (n.ndim != 2 or n.shape[1] != 3
            or not np.allclose(np.linalg.norm(n,axis=1),1.,rtol=1e-12,atol=0)):
        raise ValueError("give a table of unit normals")
    axis = np.eye(3)[np.argmin(abs(n),axis=1)]
    t = axis-(axis*n).sum(axis=1)[:,None]*n
    t /= np.linalg.norm(t,axis=1)[:,None]
    return np.stack((t,np.cross(n,t)),axis=1)


def _digest(obj):
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, allow_nan=False, default=lambda a: a.tolist()).encode()
    ).hexdigest()


def _number(x, name, positive=False):
    if type(x) not in (int, float) or not 0 <= x < np.inf or (positive and not x):
        raise ValueError(f"check {name}")
    return x


class _Assembly:
    """Batch equal-width local blocks without a square global work array."""

    def __init__(self, size, sparse):
        self.size = size
        self.blocks = {}
        self.dense = None if sparse else np.zeros((size, size))

    def add(self, dof, block):
        if self.dense is not None:
            self.dense[np.ix_(dof, dof)] += block
        elif block.any():
            indices, values = self.blocks.setdefault(len(dof), ([], []))
            indices.append(dof)
            values.append(block)

    def matrix(self):
        if self.dense is not None:
            return self.dense
        result = csr_matrix((self.size, self.size))
        for indices, values in self.blocks.values():
            result += _sparse.matrix(indices, values, self.size)
        return result


class _Partition:
    """Order traces by first cell of each body/material, then global node."""
    def __init__(self, structure, cell_bodies, cell_regions, interfaces):
        from .partition_edit import _split
        from ._partition_step import interface_blocks
        mesh = dict(structure, faces={}, cell_bodies=cell_bodies, cell_regions=cell_regions)
        groups = _split(mesh, set(cell_regions))
        cells = np.asarray(mesh["tetrahedra"])
        self.trace = np.empty_like(cells)
        self.order = []
        for (body, material), group in groups.items():
            self.trace[group["cells"]] = len(self.order)+np.asarray(group["tetrahedra"])
            self.order.extend([body, material, j] for j in group["nodes"])
        labels = list(zip(cell_bodies, cell_regions))
        self.faces, self.ids, self.blocks, self.lookup = interface_blocks(
            mesh, groups, cells, self.trace, labels, interfaces)

    def exchange(self, T, dt, stress, displacement, acceleration):
        return [dict(face, left_to_right_J=float(dt*(block[:3] @ T[ids]).sum()),
                     left_K=T[ids[:3]].tolist(), right_K=T[ids[3:]].tolist(),
                     stress_Pa=[stress[i] for i in face["cells"]],
                     relative_m=displacement[face["nodes"]].mean(axis=0).tolist(),
                     absolute_accel_m_s2=acceleration[face["nodes"]].mean(axis=0).tolist())
                for face, ids, block in zip(self.faces, self.ids, self.blocks)]


def _model(structure, links, x, T, reference, preload, T0, sparse=False, partition=None):
    """Assemble consistent mass, elastic, viscous and thermal cell operators."""
    cells = structure["tetrahedra"]
    ids = structure["material_ids"]
    laws = structure["materials"]
    if not laws or any(
        set(m)
        - {"E_Pa", "nu", "rho_kg_m3", "alpha_per_K", "viscous_s", "conductivity_W_mK", "capacity_J_m3K"}
        for m in laws
    ):
        raise ValueError("check isotropic pulse materials")
    n = len(x)
    ids = _indices(ids, len(laws), "material_ids")
    if len(ids) != len(cells) or np.asarray(cells).shape != (len(ids), 4):
        raise ValueError("give one material index per tetrahedron")
    nodes = _indices(np.ravel(cells), n, "tetrahedra").reshape(-1, 4)
    trace = nodes if partition is None else partition.trace
    mats, temperatures = [], T[trace].mean(axis=1)
    for i, temp in zip(ids, temperatures):
        law = laws[i]
        mats.append(dict(E_Pa=_law(law["E_Pa"], temp), nu=law["nu"], rho_kg_m3=law["rho_kg_m3"]))
    k, m, mass = solid_modes._assemble(x, nodes, mats, list(range(len(ids))))
    K, M = (k, m) if sparse else (k.toarray(), m.toarray())
    springs = _Assembly(x.size, True) if sparse else None
    damping, heat = _Assembly(x.size, sparse), _Assembly(len(T), sparse)
    R, capacity = np.zeros(x.size), np.zeros(len(T))
    records, dampers = [], []
    for cell, local, i, mat, temp in zip(nodes, trace, ids, mats, temperatures):
        datum = reference if preload is None else T0[cell].mean()
        law = laws[i]
        dof = (3 * cell[:, None] + np.arange(3)).ravel()
        volume, B, D, _, _ = solid._element(x[cell], **mat)
        alpha = float(_array(law.get("alpha_per_K", 0.0), (), "alpha_per_K"))
        strain = np.r_[np.full(3, alpha * (temp - datum)), np.zeros(3)]
        R[dof] += volume * B.T @ D @ strain
        records.append((dof, B, D, strain, volume))
        viscous = volume * _law(law.get("viscous_s", 0.0), temp) * B.T @ D @ B
        damping.add(dof, viscous)
        dampers.append((local, dof, viscous))
        capacity[local] += volume * _number(law["capacity_J_m3K"], "capacity", True) / 4
        grad = np.array([B[j, j::3] for j in range(3)])
        heat.add(local, volume * _law(law["conductivity_W_mK"], temp) * grad.T @ grad)

    traces = []
    for link in links:
        if set(link) - {"nodes", "axis", "stiffness_N_m", "damping_N_s_m", "conductance_W_K"}:
            raise ValueError("check link properties")
        pair = _indices(link["nodes"], n, "nodes")
        axis = _array(link["axis"], (3,), "axis")
        if (
            len(pair) not in (1, 2)
            or len(set(pair)) != len(pair)
            or abs(np.linalg.norm(axis) - 1) > 1e-10
        ):
            raise ValueError("give one or two distinct nodes and a unit axis per link")
        temp = np.mean(T[pair])
        dof = (3 * pair[:, None] + np.arange(3)).ravel()
        b = np.r_[axis, -axis][: len(dof)]
        spring = _law(link.get("stiffness_N_m", 0.0), temp)
        dashpot = _law(link.get("damping_N_s_m", 0.0), temp)
        if sparse:
            springs.add(dof, spring * np.outer(b, b))
        else:
            K[np.ix_(dof, dof)] += spring * np.outer(b, b)
        viscous = dashpot * np.outer(b, b)
        damping.add(dof, viscous)
        dampers.append((pair, dof, viscous))
        traces.append((dof, b, spring, dashpot))
        if "conductance_W_K" in link:
            if len(pair) != 2:
                raise ValueError("use paired nodes for heat conduction")
            heat.add(pair, _law(link["conductance_W_K"], temp) * np.array([[1, -1], [-1, 1]]))

    if partition is not None:
        for local, block in zip(partition.ids, partition.blocks):
            heat.add(local, block)
    C, H = damping.matrix(), heat.matrix()
    if sparse:
        K += springs.matrix()

    if preload is not None:
        spring, bias, conduction, inertia, cap, evaluate = _pulse_preload.tangent(
            preload, structure, x, T, T0, reference, sparse
        )
        K += spring
        R += bias
        H += conduction
        M += (diags if sparse else np.diag)(np.repeat(inertia, 3))
        capacity += cap
        mass += float(inertia.sum())

    geometric = structure.get("initial_stress")
    if geometric is not None:
        from ._mount_modes import _initial_stress
        if preload is not None or set(geometric) != {"stress_Pa", "displacement_m"}:
            raise ValueError("use a single initial-stress equilibrium without contact preload")
        stress0 = _array(geometric["stress_Pa"], (len(cells), 6), "stress_Pa")
        u0 = _array(geometric["displacement_m"], x.shape, "displacement_m").ravel()
        Kg = _initial_stress(x, cells, stress0)
        K += Kg if sparse else Kg.toarray()
        # The frozen tangent acts on increments from the balanced state.
        R += Kg @ u0

    def fields(u, v):
        stress, energy = [], 0.5 * v @ M @ v
        if geometric is not None:
            energy += 0.5 * (u-u0) @ Kg @ (u-u0)
        for dof, B, D, strain, volume in records:
            e = B @ u[dof] - strain
            stress.append((D @ e).tolist())
            energy += 0.5 * volume * e @ D @ e
        forces = []
        for dof, b, spring, dashpot in traces:
            elongation = b @ u[dof]
            energy += 0.5 * spring * elongation**2
            forces.append(float(spring * elongation + dashpot * (b @ v[dof])))
        output = {}
        if preload is not None:
            extra, status = evaluate(u)
            energy += extra
            output.update(
                branch=status,
                total_relative_m=(u.reshape(x.shape) + preload["displacement_m"]).tolist(),
                total_stress_Pa=(np.array(stress) + preload["stress_Pa"]).tolist(),
            )
        return dict(energy_J=float(energy), stress_Pa=stress, link_force_N=forces, **output)

    def dissipation(mid):
        power = np.zeros(len(T))
        for group, dof, block in dampers:
            power[group] += (mid[dof] @ block @ mid[dof]) / len(group)
        return power

    return K, M, C, R, H, capacity, fields, dissipation, mass


def _linear(A, rhs):
    if not issparse(A):
        return np.linalg.solve(A, rhs)
    solve = _sparse.factor(A, "unresolved pulse system")
    if rhs.ndim == 1:
        return solve(rhs)
    return np.column_stack([solve(col) for col in rhs.T])


class _Stops:
    """Positive trace closes a gap. Forces are positive in compression."""

    def __init__(self, specs, n):
        rows, columns, values, pair_rows, pair_nodes, signs = [], [], [], [], [], []
        gaps, springs, conduction = [], [], []
        for i, spec in enumerate(specs):
            if set(spec) - {"nodes", "axis", "gap_m", "stiffness_N_m", "conductance_W_K"}:
                raise ValueError("check stop inputs")
            pair = _indices(spec["nodes"], n, "stop nodes")
            axis = _array(spec["axis"], (3,), "stop axis")
            if (len(pair) not in (1, 2) or len(set(pair)) != len(pair)
                    or abs(np.linalg.norm(axis)-1) > 1e-10):
                raise ValueError("one or two distinct nodes and a unit axis per stop")
            if "conductance_W_K" in spec and len(pair) != 2:
                raise ValueError("stop heat exchange requires two nodes")
            gaps.append(float(_array(spec["gap_m"], (), "stop gap_m")))
            springs.append(_number(spec["stiffness_N_m"], "stop stiffness", True))
            conduction.append(_number(spec.get("conductance_W_K", 0.), "stop conductance"))
            for node, sign in zip(pair, [1., -1.]):
                columns.extend(3*node + np.arange(3))
                values.extend(sign*axis)
                rows.extend([i]*3)
                pair_rows.append(i)
                pair_nodes.append(node)
                signs.append(sign)
        self.B = csr_matrix((values, (rows, columns)), shape=(len(specs), 3*n))
        self.G = csr_matrix((signs, (pair_rows, pair_nodes)), shape=(len(specs), n))
        self.gap, self.k, self.h = map(np.array, (gaps, springs, conduction))

    def depth(self, u):
        return self.B @ u - self.gap

    def energy(self, u):
        return float(.5*self.k @ np.maximum(self.depth(u), 0.)**2)

    def report(self, u):
        d = self.depth(u)
        return dict(gap_m=(-d).tolist(), force_N=(self.k*np.maximum(d, 0.)).tolist(),
                    energy_J=self.energy(u))

    @staticmethod
    def add(A, B, values):
        term = B.T @ diags(values) @ B
        return A + (term if issparse(A) else term.toarray())

    def balance(self, A, rhs, free, start=None, dt=None):
        """Static active set or midpoint discrete gradient of penalty potential."""
        grid = np.ix_(free, free)
        y = np.zeros_like(rhs)
        scale = 1. if start is None else dt/2
        for iteration in range(40):
            if start is None:
                depth = self.depth(y)
                mean = np.maximum(depth, 0.)
                slope = (depth > 0).astype(float)
            else:
                depth = start + dt*(self.B @ y)
                # Integral of positive linear depth and its end derivative:
                # d(mean)/d(end) = integral of t over the closed subinterval.
                hit = (start > 0) != (depth > 0)
                f = np.divide(start, start-depth, where=hit, out=np.zeros_like(start))
                closed = np.where(hit, np.where(start > 0, f, 1-f), (depth > 0).astype(float))
                mean = .5*closed*(np.maximum(start, 0.)+np.maximum(depth, 0.))
                slope = .5*dt*np.where(hit, np.where(start > 0, f*f, 1-f*f), closed)
            force = self.B.T @ (scale*self.k*mean)
            residual = rhs - A @ y - force
            reference = np.linalg.norm(rhs[free]) + np.linalg.norm(force[free])
            if np.linalg.norm(residual[free]) <= 1e-10*reference:
                return y, None if start is None else closed
            tangent = self.add(A, self.B, scale*self.k*slope)
            y[free] += _linear(tangent[grid], residual[free])
        raise ValueError("pulse stop balance unresolved, refine step or check restraints")


def _response(K, M, C, free, drive, x, r, sparse_modes):
    grid = np.ix_(free, free)
    k, m, c = K[grid], M[grid], C[grid]
    if sparse_modes is None:
        w2, phi = eigh(k, m)
    else:
        if type(sparse_modes) is not int or not 0 <= sparse_modes <= len(free):
            raise ValueError("sparse_modes must be between zero and the free DOF count")
        _sparse.factor(k, "unrestrained or unresolved modes, check fixed and links")
        if not sparse_modes:
            if drive is not None:
                raise ValueError("harmonic requires positive sparse_modes")
            return dict(frequency_Hz=[], mode_residual=[])
        wanted = sparse_modes + int(drive is not None and sparse_modes < len(free))
        if wanted < len(free):
            start = np.random.default_rng(0).normal(size=len(free))
            w2, phi = eigsh(k, M=m, k=wanted, sigma=0., which="LM", v0=start)
        elif len(free) <= 128:
            w2, phi = eigh(k.toarray(), m.toarray())
        else:
            raise ValueError("reduce sparse_modes to avoid a full dense eigenproblem")
    if w2[0] <= len(w2) * np.finfo(float).eps * w2[-1]:
        raise ValueError("unrestrained or unresolved modes, check fixed and links")
    report = dict(frequency_Hz=(np.sqrt(w2) / (2 * np.pi)).tolist())
    if sparse_modes is not None:
        lhs, rhs = k @ phi, (m @ phi) * w2
        residual = np.linalg.norm(lhs - rhs, axis=0) / (
            np.linalg.norm(lhs, axis=0) + np.linalg.norm(rhs, axis=0))
        report["mode_residual"] = residual[:sparse_modes].tolist()
        report["frequency_Hz"] = report["frequency_Hz"][:sparse_modes]
    if drive is None:
        return report
    if set(drive) - {"frequency_Hz", "base_m_s2", "angular_rad_s2", "loads_N", "modes"}:
        raise ValueError("check harmonic drive")
    w = 2 * np.pi * _number(drive["frequency_Hz"], "frequency_Hz", True)
    count = drive.get("modes", sparse_modes or len(free))
    if sparse_modes and (type(count) is not int or count > sparse_modes):
        raise ValueError("harmonic modes must fit sparse_modes")
    solid_modes._check_count(count, w2)
    basis = phi[:, :count]
    base, force = _force(drive, x, r, M)
    D = k - w * w * m + 1j * w * c
    projected = basis.T @ D @ basis
    u = np.zeros(x.size, complex)
    modal = np.zeros_like(u)
    scale = w2[-1] + w * w + w * np.linalg.norm(basis.T @ c @ basis)
    if np.linalg.svd(projected, compute_uv=False)[-1] <= count * np.finfo(float).eps * scale:
        raise ValueError("unresolved harmonic resonance")
    norm = sparse_norm if sparse_modes else np.linalg.norm
    bound = len(free) * np.finfo(float).eps * (norm(k) + w * w * norm(m) + w * norm(c))
    if sparse_modes:
        try:
            lu = splu(D.tocsc())
        except RuntimeError as exc:
            raise ValueError("unresolved harmonic resonance") from exc
        if min(abs(lu.U.diagonal())) <= bound:
            raise ValueError("unresolved harmonic resonance")
        u[free] = lu.solve(force[free].astype(complex))
        report["harmonic_residual_N"] = float(np.linalg.norm(D @ u[free] - force[free]))
    else:
        if np.linalg.svd(D, compute_uv=False)[-1] <= bound:
            raise ValueError("unresolved harmonic resonance")
        u[free] = np.linalg.solve(D, force[free])
    modal[free] = basis @ np.linalg.solve(projected, basis.T @ force[free])
    report["harmonic"] = dict(
        modes=count,
        peak_difference_m=float(np.max(abs(u - modal))),
        **_complex("relative", "m", u.reshape(x.shape)),
        **_complex("modal", "m", modal.reshape(x.shape)),
        **_complex("inertial", "m", (u - base / w**2).reshape(x.shape)),
    )
    return report


def _force(drive, x, r, M):
    a = _array(drive.get("base_m_s2", [0.0] * 3), (3,), "base_m_s2")
    alpha = _array(drive.get("angular_rad_s2", [0.0] * 3), (3,), "angular_rad_s2")
    base = (a + np.cross(alpha, r)).ravel()
    return base, _array(drive.get("loads_N", np.zeros_like(x)), x.shape, "loads_N").ravel() - M @ base


def _model_key(structure, thermal, links, pivot_m, preload, sparse_modes, stops):
    key = _digest(
        ["solid-pulse-1", structure, thermal, links, pivot_m] + ([] if preload is None else [preload])
    )
    if sparse_modes is not None:
        key = _digest([key, sparse_modes])
    return _digest([key, stops]) if stops else key


def _trace(contact):
    """Keep interval and endpoint stencils distinct across remeshing."""
    return dict(nodes=np.asarray(contact.search.columns, int).reshape(-1,6).tolist(),
                weights=np.asarray(contact.search.weights).reshape(-1,6).tolist(),
                normal=contact.normal.tolist(), patch=contact.index.tolist())


def solve(
    *,
    structure,
    thermal,
    segments,
    links=(),
    pivot_m=(0.0, 0.0, 0.0),
    initial=None,
    restart=None,
    harmonic=None,
    preload=None,
    readout=None,
    sparse_modes=None,
    stops=(),
    equilibrium=False,
    base_impulse=False,
    trace_faces=False,
):
    """Advance nonempty segments. Restart with unchanged model and a new drive list."""
    if set(structure) - {"nodes_m", "tetrahedra", "materials", "material_ids", "fixed", "frame", "initial_stress"}:
        raise ValueError("check P1 structure")
    frame = structure["frame"]
    if not isinstance(frame, str) or not frame.strip() or not segments:
        raise ValueError("supply frame and segments")
    n = len(structure["nodes_m"])
    x = _array(structure["nodes_m"], (n, 3), "nodes_m")
    r = x - _array(pivot_m, (3,), "pivot_m")
    reference = _number(thermal["reference_K"], "reference_K", True)
    if set(thermal) - {"reference_K", "initial_K", "bath_K", "bath_W_K", "partition", "baths",
                       "fixed_K", "conductivity_law", "capacity_law"}:
        raise ValueError("check thermal inputs")
    partition = None
    if "partition" in thermal:
        if links or preload is not None or stops or readout is not None:
            raise ValueError("split temperatures require bonded cells without links, stops or optical readout")
        partition = _Partition(structure, **thermal["partition"])
    reservoirs = []
    if thermal.get("baths"):
        from .surface_contact import _reservoirs
        if partition is not None:
            raise ValueError("use trace bath_W_K on split thermal grids")
        reservoirs = _reservoirs(structure, x, thermal["baths"])
    nt = n if partition is None else len(partition.order)
    from ._pulse_heat import Boundary
    boundary = Boundary(thermal, structure, x, nt)
    bath = _array(thermal.get("bath_K", [reference] * nt), (nt,), "bath_K")
    conductance = _array(thermal.get("bath_W_K", [0.0] * nt), (nt,), "bath_W_K")
    if min(bath) <= 0 or min(conductance) < 0:
        raise ValueError("check bath_K and bath_W_K")
    sparse = sparse_modes is not None
    key = _model_key(structure, thermal, links, pivot_m, preload, sparse_modes, stops)
    active = isinstance(stops, dict)
    tracking = active and stops.get("search") == "follower"
    reentry = tracking and stops.get("reentry",False)
    swept = active and stops.get("search") == "swept"
    area_search = swept or (active and stops.get("search") == "area")
    faces = active or stops == "preload_faces"
    if active:
        from ._pulse_active import Axial, Search
        if (set(stops)-{"preload_faces", "supports", "search", "layers","reentry","current_area"}
                or any(not tracking or type(stops[k]) is not bool
                       for k in ("reentry","current_area") if k in stops)
                or ("layers" in stops and (not area_search or stops["layers"] not in ("share", "front")))
                or stops.get("preload_faces") is not True or (not area_search and not tracking and type(stops.get("search", False)) is not bool)):
            raise ValueError("select preload_faces with optional supports and search, layers share/front for area or swept")
    if tracking and (not (preload or {}).get("projection", {}).get("skins") or equilibrium):
        raise ValueError("follower search requires exported skins and dynamic steps")
    if preload and "projection" in preload and not tracking and (
            stops != "preload_faces" or "skins" in preload["projection"]):
        raise ValueError("use matching preload_faces mode for follower projection")
    if faces:
        contact = _pulse_faces.Faces(preload, structure, x)
        if active:
            supports = _Stops(stops.get("supports", []), n)
            if area_search:
                from ._pulse_area import Area, Swept
                contact.search = (Swept if swept else Area)(
                    contact, preload["patches"], x, stops.get("layers") == "front")
            elif tracking:
                from ._follower_pulse import Tracking
                contact.search = Tracking(contact, preload["projection"], x)
                contact.search.current_area = stops.get("current_area",False)
            elif stops.get("search"):
                contact.search = Search(contact, preload["patches"], x)
        # Keep ties, foundation and bonds. Exclude the entire frozen interface.
        preload = dict(preload, _active_axial=active, patches=[], effective_gap_m=[], pressure_Pa=[],
                       state=[], shear_Pa=np.empty((0, 3)), conductance_W_K=[])
    else:
        contact = _Stops(stops, n) if stops else None
    if type(equilibrium) is not bool:
        raise ValueError("equilibrium must be boolean")
    if restart is not None:
        state = restart["state"]
        if initial is not None or restart["sha256"] != _digest([key, state]):
            raise ValueError("restart requires matching model, intact state and no initial")
    else:
        state = {} if initial is None else initial
        allowed = {"relative_m", "velocity_m_s", "base_velocity_m_rad_s", "temperature_K"}
        if faces:
            allowed.add("source_shear_Pa" if area_search else "shear_tangent_Pa")
        if active and contact.ties.cores:
            allowed.add("tie_core_K")
        if set(state) - allowed:
            raise ValueError("give relative initial position and velocity")
    time = state.get("time_s", 0.0)
    T0 = _array(thermal["initial_K"], (nt,), "initial_K")
    T = _array(state.get("temperature_K", thermal["initial_K"]), (nt,), "initial_K")
    if min(T) <= 0:
        raise ValueError("use positive initial_K")
    u, v, shift, speed = [
        _array(state.get(k, np.zeros_like(x)), x.shape, k).ravel().copy()
        for k in ("relative_m", "velocity_m_s", "shift_m", "speed_m_s")
    ]
    if "base_velocity_m_rad_s" in state:
        twist = _array(state["base_velocity_m_rad_s"], (6,), "base_velocity_m_rad_s")
        speed = (twist[:3]+np.cross(twist[3:], r)).ravel()
    initial_return = None
    if faces:
        if active:
            contact.axial = Axial(contact, supports, T0, reference)
            if restart is not None and contact.ties.cores:
                contact.ties.commit(state["tie_cores"])
            elif "tie_core_K" in state:
                # Initialize dynamic temperatures only after fixing the preload bias.
                cores = contact.axial.cores()
                values = _array(state["tie_core_K"], (len(cores),), "tie_core_K")
                if np.min(values) <= 0:
                    raise ValueError("give positive tie_core_K")
                for item, value in zip(cores, values):
                    item["core_K"] = float(value)
                contact.ties.commit(cores)
            contact.axial.update(T, reference)
            if contact.search:
                contact.search.map(contact, u)
        if area_search:
            if restart is not None:
                if len(contact.area):
                    contact.q = _array(state["shear_Pa"], (len(contact.area),3), "shear_Pa")
                elif state["shear_Pa"] != []:
                    raise ValueError("unexpected shear outside area")
            elif "source_shear_Pa" in state:
                if state["source_shear_Pa"] is None:
                    raise ValueError("give source_shear_Pa as a nodal table")
                trial = contact.search.source_memory(contact, state["source_shear_Pa"])
                _,contact.q,_,initial_return,_,_ = contact.trial(u,u,trial)
            else:
                contact.q = contact.trial(u, np.zeros_like(u), contact.q)[1]
        elif tracking and restart is None and "shear_tangent_Pa" not in state:
            contact.q = contact.trial(u, np.zeros_like(u), contact.q)[1]
        elif restart is None and "shear_tangent_Pa" in state:
            tau = _array(state["shear_tangent_Pa"], (len(contact.area),2), "shear_tangent_Pa")
            trial = np.einsum("ijk,ij->ik", shear_basis(contact.normal),tau)
            _,contact.q,_,initial_return,_,_ = contact.trial(u,u,trial)
        else:
            contact.q = (_array(state["shear_Pa"], contact.q0.shape, "shear_Pa")
                     if restart is not None else contact.trial(u, np.zeros_like(u), contact.q0)[1])
    if reentry:
        contact.search.memory = list(state.get("dormant_shear",[None]*len(contact.area)))
    model = _model(structure, links, x, T, reference, preload, T0, sparse, partition)
    steps = []
    invalid_s = state.get("invalid_since_s")
    if readout is not None:
        offset = 0.0 if preload is None else np.asarray(preload["displacement_m"])
        initial_face = offset + (u + shift).reshape(x.shape)
        history = [dict(time_s=time,temperature_K=T.tolist(),structure=dict(displacement_m=initial_face))]
    for segment in segments:
        if set(segment) - {"dt_s", "fixed", "loads_N", "base_m_s2", "angular_rad_s2", "power_W"}:
            raise ValueError("check segment inputs")
        dt = _number(segment["dt_s"], "dt_s", True)
        if time + dt <= time or not np.isfinite(time + dt):
            raise ValueError("unresolved time step")
        fixed = _indices(segment.get("fixed", structure.get("fixed", [])), x.size, "fixed")
        if preload is not None and set(structure["fixed"]) - set(fixed):
            raise ValueError("cannot release original preload restraints")
        free = np.setdiff1d(np.arange(x.size), fixed)
        if not len(free):
            raise ValueError("need at least one free DOF")
        grid = np.ix_(free, free)
        K, M, C, R, H, capacity, fields, dissipation, mass = model
        v_entry = v
        incoming = fields(u, v)
        before = incoming["energy_J"] + (contact.energy(u) if contact else 0.)
        if preload is not None and invalid_s is None and not incoming["branch"]["within"]:
            invalid_s = time
        # Project both state vectors in the consistent mass metric.
        delta = np.zeros((x.size, 2))
        delta[fixed] = -np.column_stack((u[fixed], v[fixed]))
        delta[free] = _linear(M[grid], -(M @ delta)[free])
        if faces and np.any(delta[:, 0]):
            contact.q = contact.trial(u+delta[:, 0], u, contact.q)[1]
        u, v = u + delta[:, 0], v + delta[:, 1]
        if active and contact.search and np.any(delta[:, 0]):
            contact.search.map(contact, u)
            contact.q = contact.trial(u, u, contact.q)[1]
        projected = fields(u, v)
        tangent = K
        if faces:
            tangent = contact.tangent(K, u)
        elif contact:
            start = contact.depth(u)
            tangent = contact.add(K, contact.B, contact.k*(start > 0))
        result = _response(tangent, M, C, free, harmonic, x, r, sparse_modes)
        if faces and harmonic is not None:
            result["harmonic"]["faces"] = contact.envelope(
                u, contact.q, result["harmonic"], T, reference)
        switch = projected["energy_J"] + (contact.energy(u) if contact else 0.) - before
        if preload is not None:
            result["entry_branch"] = projected["branch"]
        base, force = _force(segment, x, r, M)
        system = M + dt*C/2 + dt**2*K/4
        demand = M @ v + dt*(force + R - K @ u)/2
        if faces:
            result["entry_stops"] = contact.report(u, contact.q)
            if reentry:
                contact.search.remember(contact,u,time)
            if initial_return is not None:
                result["entry_stops"]["initial_return"] = initial_return.tolist()
                initial_return = None
            if area_search:
                geometry = dict(result["entry_stops"]["geometry"])
                geometry.pop("entered_m2")
                result["entry_stops"]["geometry"] = geometry
            if swept:
                contact, interval = contact.search.advance(contact, system, demand, free, u, dt)
                mid, h, friction, numerical, detail = interval
                # Trace impulses exclude the pre-balanced preload and ties.
                traction = (np.asarray(detail["normal_impulse_N_s"])[:,None]*contact.normal
                            + np.asarray(detail["shear_impulse_N_s"]).reshape(-1,3))
                nodal = contact.G.T @ traction
                arm = r+(contact.offset+u+.5*dt*mid).reshape(x.shape)
                detail.update(trace_impulse_N_s=nodal.tolist(),
                              trace_moment_N_m_s=np.cross(arm,nodal).sum(axis=0).tolist())
                detail["interval_changed"] = detail["changed"]
                detail["changed"] = []
            else:
                mid, h, friction, numerical, detail = contact.advance(system, demand, free, u, dt)
            if tracking or (trace_faces and area_search):
                detail["interval_trace"] = _trace(contact)
            if tracking:
                detail["interval_share"] = contact.share.tolist()
                # Two sides use the same impulse, with opposite sign, at
                # distinct material velocities in the support frame.
                impulse = (np.asarray(detail["normal_impulse_N_s"])[:,None]*contact.normal
                           + np.asarray(detail["shear_impulse_N_s"]))
                for side,weights in (("source",contact.G.maximum(0)),("target",contact.G.minimum(0))):
                    detail[side+"_work_J"] = ((weights @ mid.reshape(-1,3))*impulse).sum(axis=1).tolist()
                sliding = (np.asarray(detail["state"])=="slip") & (contact.params[2]>0)
            H = _Stops.add(H, contact.G, h)
            if active:
                axial = contact.axial
                initial_active = axial.depth(u)>0
                support_h = supports.h*np.asarray(detail["active_fraction"][len(axial.ties.k):])
                H = supports.add(H, supports.G, support_h)
            result.update(slip_J=float(friction.sum()), shear_discretization_J=float(numerical))
        elif contact:
            mid, closed = contact.balance(system, demand, free, start, dt)
            H = contact.add(H, contact.G, contact.h*closed)
            result["entry_stops"] = contact.report(u)
        else:
            mid = np.zeros_like(u)
            mid[free] = _linear(system[grid], demand[free])
        u, v = u + dt * mid, 2 * mid - v
        if base_impulse:
            # All restraints and foundations ride on the same base. Include
            # switches, distributed inertia and the applied nodal impulses.
            applied = np.asarray(segment.get("loads_N", np.zeros_like(x)), float)
            dp = (M @ (v-v_entry+dt*base)).reshape(x.shape)
            reaction = dt*applied - dp
            result["on_base_N_s"] = reaction.sum(axis=0).tolist()
            result["on_base_Nm_s"] = np.cross(r,reaction).sum(axis=0).tolist()
            # Work on the solid in the inertial frame. A velocity reset
            # transfers momentum at entry speed, before the midpoint hold.
            projected_impulse = M @ delta[:, 1]
            mean_speed = speed + .5*dt*base
            support = speed @ projected_impulse - mean_speed @ (
                reaction.ravel() + projected_impulse)
            nodal = dt * applied.ravel() @ (mid + mean_speed)
            # K(v+s)-K(v) at each endpoint, preserving the existing
            # relative energy including all springs and stop storage.
            end_speed = speed + dt*base
            correction = ((v+.5*end_speed) @ (M @ end_speed)
                          - (v_entry+.5*speed) @ (M @ speed))
            result.update(base_work_J=float(support), nodal_work_J=float(nodal),
                          kinetic_correction_delta_J=float(correction),
                          projection_base_work_J=float(speed @ projected_impulse))
        shift += dt * speed + 0.5 * dt**2 * base
        speed += dt * base
        start_s = time
        time += dt
        drive = float(dt * force @ mid)
        loss = dt * dissipation(mid)
        damping = float(loss.sum())
        if faces:
            loss += friction
        power = _array(segment.get("power_W", np.zeros(nt)), (nt,), "power_W")
        previous = T
        heat = (diags if sparse else np.diag)(capacity + dt * conductance) + dt * H
        supply = capacity * T + loss + dt * (power + conductance * bath)
        for R_bath, ambient in reservoirs:
            heat += dt * (R_bath if sparse else R_bath.toarray())
            supply += dt * (R_bath @ np.full(nt, ambient))
        core_heat = 0.
        if active and contact.ties.cores:
            # Schur complement of the implicit bearing/core system in W/K.
            heat, supply = contact.ties.core_operator(dt, csr_matrix(heat/dt), supply/dt)
            if not sparse:
                heat = heat.toarray()
            if boundary.fixed.size or boundary.c or boundary.k:
                # Material corrections and thermostat reactions use joules.
                heat, supply = heat * dt, supply * dt
        T, capacity = boundary.step(heat, supply, previous, capacity, dt, result)
        if active and contact.ties.cores:
            cores = contact.ties.core_state(T, dt)
            core_heat = dt*sum(item["storage_W"] for item in cores)
            contact.ties.commit(cores)
            result.update(tie_cores=cores, core_stored_J=core_heat)
        if min(T) <= 0 or not np.isfinite(T).all():
            raise ValueError("invalid temperature after heat step")
        model = _model(structure, links, x, T, reference, preload, T0, sparse, partition)
        end_K, _, end_C, end_R, _, _, end_fields, _, _ = model
        sampled = end_fields(u, v)
        # Acceleration on the updated thermal state, before the next switch.
        rhs = force + end_R - end_C @ v - end_K @ u
        parameter = sampled["energy_J"] - fields(u, v)["energy_J"]
        if faces:
            transferred = (dt*h*(contact.G @ T)).tolist()
            if active:
                cold = contact.energy(u)
                axial.update(T, reference)
                warm = contact.energy(u)
                result["axial_parameter_J"] = warm-cold
                parameter += warm-cold
                rhs += axial.reaction(u)
                detail["support_transferred_J"] = (dt*support_h*(supports.G @ T)).tolist()
                changed = np.flatnonzero(initial_active != (axial.depth(u)>0))
                detail["changed"].extend((len(contact.area)+changed).tolist())
                if axial.ties.guides:
                    old_guides = result["entry_stops"]["axial"]["guides"]
                    new_guides = axial.report(u)["guides"]
                    first = len(contact.area)+len(initial_active)
                    detail["changed"].extend(first+j for j, (a,b) in enumerate(zip(old_guides,new_guides))
                                             if (a["margin_m"]<0) != (b["margin_m"]<0))
                if contact.search:
                    detail["interval_target"] = contact.search.target
                    if swept:
                        detail["interval_geometry"] = contact.search.geometry
                        parameter += detail["midpoint_remap_J"]
                    contact.search.map(contact, u)
                    if reentry:
                        detail["reentered"] = contact.search.recover(contact,u,time)
                    _, contact.q, _, remapped_state, _, _ = contact.trial(u, u, contact.q)
                    detail["interval_state"] = detail["state"]
                    detail["state"] = remapped_state.tolist()
                    result["remap_J"] = contact.energy(u)-warm
                    parameter += result["remap_J"]
                    if area_search:
                        old = result["entry_stops"]["geometry"]
                        new = contact.search.geometry
                        detail.setdefault("interval_geometry", old)
                        def pairs(geometry):
                            return set(zip(geometry["patch"], geometry["source"], geometry["target"]))
                        detail["entered_pairs"] = [list(key) for key in sorted(pairs(new)-pairs(old))]
                        detail["departed_pairs"] = [list(key) for key in sorted(pairs(old)-pairs(new))]
                        switch_face = np.array([], int)
                        if swept:
                            transient = pairs(detail["interval_geometry"])-pairs(old)-pairs(new)
                            detail["transient_pairs"] = [list(key) for key in sorted(transient)]
                            # A newly sampled triangle need not use the same
                            # Gauss ordering. Compare open/loaded sets per pair.
                            def branches(g, pressure):
                                return set(zip(g["patch"],g["source"],g["target"],
                                               np.asarray(pressure)>0))
                            if branches(old,result["entry_stops"]["pressure_Pa"]) != branches(
                                    new, contact.depth(u)):
                                detail["changed"].append(-2)
                            # A transition from partial sharing to distinct
                            # visible regions can preserve both pair sets.
                            def shares(g):
                                return set(zip(g["patch"],g["source"],g["target"],g["multiplicity"]))
                            if pairs(old) == pairs(new) and shares(old) != shares(new):
                                detail["changed"].append(-3)
                            if transient or (pairs(old) & pairs(new))-pairs(detail["interval_geometry"]):
                                switch_face = np.array([-1])
                        if detail["entered_pairs"] or detail["departed_pairs"]:
                            switch_face = np.array([-1])
                    else:
                        switch_face = np.flatnonzero((np.array(result["entry_stops"]["pressure_Pa"])>0)
                                                      != (contact.depth(u)>0))
                    if tracking:
                        detail["endpoint_patch"] = contact.index.tolist()
                        detail["endpoint_area_m2"] = contact.area.tolist()
                        changed = [i for i,(a,b) in enumerate(zip(
                            detail["interval_target"], contact.search.target)) if a != b]
                        detail["partner_changes"] = changed
                        # Retain the interval branch only on a loaded continuation.
                        sliding &= contact.depth(u)>0
                        for i in changed:
                            a,b = detail["interval_target"][i],contact.search.target[i]
                            if a is None or b is None or a[0]!=b[0]:
                                sliding[i] = False
                        detail["sliding"] = sliding.tolist()
                        detail["changed"].extend(changed)
                    detail["changed"] = sorted(set(detail["changed"]).union(switch_face.tolist()))
            if tracking or (trace_faces and area_search):
                detail["endpoint_trace"] = _trace(contact)
            final = contact.report(u, contact.q)
            if area_search:
                final.update(contact.search.source_memory(contact))
            sampled["energy_J"] += final["energy_J"]
            rhs += contact.reaction(np.asarray(final["pressure_Pa"]), contact.q)
            result["stops"] = dict(**final, **detail, transferred_J=transferred)
        elif contact:
            final = contact.report(u)
            sampled["energy_J"] += final["energy_J"]
            rhs -= contact.B.T @ final["force_N"]
            changed = np.flatnonzero((start > 0) != (contact.depth(u) > 0))
            result["stops"] = dict(**final, closed_fraction=closed.tolist(),
                                   changed=changed.tolist(),
                                   transferred_J=(dt*closed*contact.h*(contact.G @ T)).tolist())
        if equilibrium:
            static = np.zeros_like(u)
            if faces:
                static, face_report = contact.equilibrium(end_K, force+end_R, free, u)
                dynamic_contact = contact
                if area_search:
                    for _ in range(40):
                        contact = deepcopy(dynamic_contact)
                        contact.search.map(contact, static)
                        updated, face_report = contact.equilibrium(end_K, force+end_R, free, u)
                        if np.linalg.norm(updated-static) <= 1e-12*max(1.,np.linalg.norm(static)):
                            static = updated
                            break
                        static = updated
                    else:
                        raise ValueError("static area search unresolved, refine load increment")
                elif contact.search:
                    for _ in range(30):
                        previous_map = contact.G
                        contact.search.map(contact, static)
                        static, face_report = contact.equilibrium(end_K, force+end_R, free, u)
                        if np.max(abs(previous_map-contact.G)) <= 1e-11:
                            break
                    else:
                        raise ValueError("static face search unresolved, refine load increment")
            elif contact:
                static, _ = contact.balance(end_K, force+end_R, free)
            else:
                static[free] = _linear(end_K[grid], (force+end_R)[free])
            check = end_fields(static, np.zeros_like(v))
            check["relative_m"] = static.reshape(x.shape).tolist()
            if contact:
                check["stops"] = face_report if faces else contact.report(static)
                check["energy_J"] += check["stops"]["energy_J"]
            if faces:
                tangent = contact.tangent(end_K, static)
                check.update(_response(tangent, M, end_C, free, harmonic, x, r, sparse_modes))
                if harmonic is not None:
                    q = np.asarray(face_report["shear_Pa"])
                    check["harmonic"]["faces"] = contact.envelope(
                        static, q, check["harmonic"], T, reference)
                if active:
                    settled = dict(time_s=time, temperature_K=T.tolist(),
                                   relative_m=check["relative_m"], velocity_m_s=np.zeros_like(x).tolist(),
                                   shift_m=shift.reshape(x.shape).tolist(), speed_m_s=speed.reshape(x.shape).tolist(),
                                   shear_Pa=face_report["shear_Pa"], invalid_since_s=invalid_s)
                    if contact.ties.cores:
                        settled["tie_cores"] = contact.axial.cores()
                    check["restart"] = dict(state=settled, sha256=_digest([key, settled]))
                    check["reset_J"] = check["energy_J"]-sampled["energy_J"]
                    if area_search:
                        contact = dynamic_contact
                    elif contact.search:
                        contact.search.map(contact, u)
            result["equilibrium"] = check
        acceleration = np.zeros_like(u)
        acceleration[free] = _linear(M[grid], rhs[free])
        if partition is not None:
            result["interfaces"] = partition.exchange(
                T, dt, sampled["stress_Pa"], u.reshape(x.shape), (base+acceleration).reshape(x.shape))
            result["trace_stored_J"] = (capacity*(T-previous)).tolist()
            result["trace_rejected_J"] = (dt*conductance*(T-bath)).tolist()
        stored = float(capacity @ (T - previous)+core_heat)
        rejected = float(dt * conductance @ (T - bath))
        rejected += sum(result.get("thermostat_out_J", {}).values())
        if reservoirs:
            result["bath_out_J"] = [float(dt * (R @ (T-t)).sum()) for R, t in reservoirs]
            rejected += sum(result["bath_out_J"])
        result.update(
            **sampled,
            time_s=time,
            fixed=fixed.tolist(),
            before_J=before,
            relative_m=u.reshape(x.shape).tolist(),
            velocity_m_s=v.reshape(x.shape).tolist(),
            inertial_m=(u + shift).reshape(x.shape).tolist(),
            inertial_m_s=(v + speed).reshape(x.shape).tolist(),
            absolute_accel_m_s2=(base + acceleration).reshape(x.shape).tolist(),
            support_N=(M @ acceleration - rhs).reshape(x.shape).tolist(),
            projection_m=delta[:, 0].reshape(x.shape).tolist(),
            impulse_N_s=(M @ delta[:, 1]).reshape(x.shape).tolist(),
            temperature_K=T.tolist(),
            switch_J=switch,
            drive_J=drive,
            parameter_work_J=parameter,
            damping_J=damping,
            deposited_J=loss.tolist(),
            stored_J=stored,
            rejected_J=rejected,
            input_J=float(dt * power.sum()),
            thermal_residual_J=float(stored + rejected - dt * power.sum() - loss.sum()),
            mechanical_residual_J=float(
                sampled["energy_J"] - before - switch - drive + loss.sum() - parameter + (numerical if faces else 0.)
            ),
        )
        if preload is not None:
            if invalid_s is None and not projected["branch"]["within"]:
                invalid_s = start_s
            if invalid_s is None and not sampled["branch"]["within"]:
                invalid_s = time
        if preload is not None or readout is not None:
            result["invalid_since_s"] = invalid_s
        if readout is not None:
            d = offset + (u + shift).reshape(x.shape)
            history.append(dict(time_s=time,temperature_K=T.tolist(),structure=dict(displacement_m=d)))
        steps.append(result)
    state = dict(
        time_s=time,
        temperature_K=T.tolist(),
        relative_m=u.reshape(x.shape).tolist(),
        velocity_m_s=v.reshape(x.shape).tolist(),
        shift_m=shift.reshape(x.shape).tolist(),
        speed_m_s=speed.reshape(x.shape).tolist(),
    )
    if faces:
        state["shear_Pa"] = contact.q.tolist()
        if tracking:
            state["sliding"] = sliding.tolist()
            if reentry:
                state["dormant_shear"] = contact.search.memory
        if active and contact.ties.cores:
            state["tie_cores"] = contact.axial.cores()
    output = dict(frame=frame, mass_kg=mass, steps=steps)
    if partition is not None:
        output["thermal_order"] = partition.order
    if preload is not None:
        state["invalid_since_s"] = invalid_s
    if preload is not None or readout is not None:
        output["invalid_since_s"] = invalid_s
    if readout is not None and invalid_s is None:
        from ._tag_pose import observe
        surfaces = {tuple(label):faces for label, faces in readout["surfaces"]}
        if len(surfaces) != len(readout["surfaces"]):
            raise ValueError("duplicate observation surface")
        output["inertial_observations"] = observe(
            x, surfaces, dict(frame=frame,history=history), readout["observations"])
    return dict(output,restart=dict(state=state,sha256=_digest([key,state])))


def to_event(*, segment, tolerance_s, **case):
    """Bisect one bracketed stop change and return a restart and unused drive."""
    tolerance = _number(tolerance_s, "tolerance_s", True)
    left, right = 0., _number(segment["dt_s"], "dt_s", True)
    if not case.get("stops"):
        raise ValueError("supply stops for event search")
    segment = dict(segment)
    fraction = None
    curved = "sweep_curve" in segment
    curve = segment.pop("sweep_curve", None)
    if curved and (curve not in ("quadratic", "bisector", "closure", "partners") or "sweep_fraction" not in segment):
        raise ValueError("use quadratic, bisector, closure or partners sweep_curve with sweep_fraction")
    if "sweep_fraction" in segment:
        from ._pulse_area import chord_candidates
        fraction = _number(segment.pop("sweep_fraction"), "sweep_fraction", True)
        if (not isinstance(case["stops"], dict) or case["stops"].get("search") != "swept"
                or fraction > 1):
            raise ValueError("use sweep_fraction <= 1 with swept search")
    trials = []
    while True:
        result = solve(**case, segments=[dict(segment, dt_s=right)])
        if fraction is None:
            break
        row = result["steps"][0]
        state = (case["restart"]["state"] if case.get("restart") is not None
                 else case.get("initial") or {})
        ref = np.asarray(case["structure"]["nodes_m"]) + case["preload"]["displacement_m"]
        start = ref + state.get("relative_m",0.) + row["projection_m"]
        end = ref+row["relative_m"]
        if curved:
            from ._pulse_area import curve_candidates
            candidates, limit = curve_candidates(case["preload"]["patches"], start, end,
                                                  right*np.asarray(row["velocity_m_s"]), fraction, tolerance/right,
                                                  moving=curve != "quadratic")
            if curve == "partners":
                from ._stage_windows import audit
                windows, witness = audit(case, [row], tolerance, 16)
                if witness is not None:
                    limit = min(limit,(witness-state.get("time_s",0.))/right)
            if curve == "closure":
                from ._pulse_closure import normals, restrict
                patches = case["preload"]["patches"]
                if not trials:
                    directions = normals(case["structure"], patches)
                limit = min(limit, restrict(candidates, patches, directions, start, end,
                                            right*np.asarray(row["velocity_m_s"]), tolerance/right))
        else:
            candidates, limit = chord_candidates(case["preload"]["patches"], start, end, fraction)
        trials.append(dict(dt_s=right,candidates=candidates))
        if curve == "partners":
            trials[-1].update(partner_windows=windows, witness_s=witness)
        if limit >= 1:
            break
        if len(trials) >= 32:
            raise ValueError("swept travel unresolved, reduce max_step_s")
        right *= min(.95,limit)
    def finish(bracket):
        remaining = segment["dt_s"]-right
        if fraction is not None:
            segment["sweep_fraction"] = fraction
            if curved:
                segment["sweep_curve"] = curve
            stop = result["steps"][0]["stops"]
            stop["sweep_trials"] = trials
            if curve == "closure":
                from ._pulse_closure import coverage
                # Event bisection changes the endpoint and thus the whole
                # quadratic path. Never scale a discarded trial's windows.
                if trials[-1]["dt_s"] != right:
                    row = result["steps"][0]
                    origin = ref + state.get("relative_m",0.) + row["projection_m"]
                    target = ref + row["relative_m"]
                    step = right*np.asarray(row["velocity_m_s"])
                    accepted, _ = curve_candidates(patches,origin,target,step,fraction,
                                                   tolerance/right,moving=True)
                    restrict(accepted,patches,directions,origin,target,step,tolerance/right)
                else:
                    accepted = trials[-1]["candidates"]
                stop["closure_audit"] = coverage(accepted,right)
        return dict(result=result, remaining=dict(segment, dt_s=remaining) if remaining else None,
                    bracket_s=bracket, **(dict(advanced_s=right) if fraction is not None else {}))
    if not result["steps"][0]["stops"]["changed"]:
        return finish(None)
    while right-left > tolerance:
        mid = left+(right-left)/2
        if not left < mid < right:
            raise ValueError("event time unresolved")
        trial = solve(**case, segments=[dict(segment, dt_s=mid)])
        if trial["steps"][0]["stops"]["changed"]:
            right, result = mid, trial
        else:
            left = mid
    return finish([left,right])


def settling(result, *, displacement_m, speed_m_s, dwell_s):
    """Assess the final uninterrupted run of samples near each hot equilibrium."""
    position = _number(displacement_m, "displacement_m")
    speed = _number(speed_m_s, "speed_m_s")
    dwell = _number(dwell_s, "dwell_s", True)
    since = None
    samples = []
    for row in result["steps"]:
        if "equilibrium" not in row:
            raise ValueError("request equilibrium=True to compare the actual dynamic history")
        delta = np.asarray(row["relative_m"])-row["equilibrium"]["relative_m"]
        peak = float(np.linalg.norm(delta, axis=1).max())
        velocity = float(np.linalg.norm(row["velocity_m_s"], axis=1).max())
        within = peak <= position and velocity <= speed and row.get("invalid_since_s") is None
        time = row["time_s"]
        if not within:
            since = None
        elif since is None:
            since = time
        samples.append(dict(time_s=time, peak_m=peak, peak_m_s=velocity, within=within))
    confirmed = since is not None and samples[-1]["time_s"]-since >= dwell
    return dict(samples=samples, confirmed=confirmed, since_s=since if confirmed else None)

"""Replay a complete preparation and return on independent thermal layers."""
import json

import numpy as np
from scipy.sparse import diags

from os_physics import _sparse, assembly, mesh
from os_physics.contact_heat import relocation_profile
from os_physics.contact_heat import interval, positivity, axial_conduction, operator, lumped_substeps
from .shoe_strip_factor import _strip, _strip_weights
from .shoe_strip_pulse import pulse
from .shoe_strip_sequence import path


def _weights(yz, n, knots=None):
    """Vertex indices and P1 weights on the x+ triangulation."""
    scaled = np.clip(yz*(n/.01), 0., n)
    if knots is not None:
        scaled = np.interp(yz, knots*.01, np.arange(n+1))
    base = np.minimum(scaled.astype(int), n-1)
    y, z = scaled-base
    corner = base[0]+(n+1)*base[1]
    return ([corner, corner+(1 if y >= z else n+1), corner+n+2],
            [1-max(y, z), abs(y-z), min(y, z)])


def _sample_history(rows, chart, divisions):
    """Reproduce coarse pressure and zero-anchor trial fields at thermal nodes."""
    weights = [_weights(point, divisions) for point in chart["yz_m"]]
    samples = []
    for row in rows:
        p = np.asarray(row["signed_Pa"])
        t = np.asarray(row["trial_Pa"])
        samples.append(dict(yz_m=chart["yz_m"].tolist(), local_faces=chart["local_faces"].tolist(),
                            ramp=row["ramp"], restarted=row["restarted"], mu=row["mu"],
                            signed_Pa=[float(w @ p[ids]) for ids, w in weights],
                            trial_Pa=[(w @ t[ids]).tolist() for ids, w in weights]))
    return samples


def _lump(operator):
    return diags(np.asarray(operator.sum(axis=1)).ravel(), format="csr")


def _support(pressure, faces):
    # P1 weight at a node can collect positive heat on an adjacent
    # triangle even when the node itself is on the open side.
    active = np.max(pressure[:, faces], axis=(0, 2)) > 0.
    mask = np.zeros(pressure.shape[1], bool)
    mask[faces[active]] = True
    return mask


def _timing(loads, steps, ids, measure, size, matrices, positions_m=None, support=None):
    """Discrete exposure extrema for unknown heat timing within each bin."""
    if np.any(loads < 0):
        raise ValueError("timing bounds require nonnegative nodal energies")
    ticks = len(loads)*steps//3
    carry = np.zeros(size)
    weights = np.empty((len(loads), steps, len(ids)))
    for i in reversed(range(3*ticks)):
        lhs, rhs = matrices(i)
        if i+1 >= 2*ticks:
            endpoint = i+1 in (2*ticks, 3*ticks)
            carry[ids] += (.5 if endpoint else 1.)*measure/ticks
        z = _sparse.factor(lhs.T, "check thermal adjoint")(carry)
        weights[divmod(i, steps)] = z[ids]
        carry = rhs.T @ z
    terms = weights*loads[:, None, :]
    together = terms.sum(axis=2)
    restricted = None
    if support is not None:
        unsupported = (loads > 0) & ~support.any(axis=1)
        if np.any(unsupported):
            restricted = dict(unresolved="positive input has no supported substep",
                              unsupported_J=float(loads[unsupported].sum()))
        else:
            restricted = dict(lower=relocation_profile(loads, weights, maximize=False,
                                                       positions_m=positions_m, support=support),
                              upper=relocation_profile(loads, weights, maximize=True,
                                                       positions_m=positions_m, support=support),
                              allowed=int(support.sum()), total=int(support.size))
    return dict(supported=restricted,
                lower=relocation_profile(loads, weights, maximize=False, positions_m=positions_m),
                upper=relocation_profile(loads, weights, maximize=True, positions_m=positions_m),
                uniform_K=float(together.mean(axis=1).sum()),
                common_K=[float(op(together, axis=1).sum()) for op in (np.min, np.max)],
                independent_K=[float(op(terms, axis=1).sum()) for op in (np.min, np.max)])


def compare(slide_first, travel_m=.2e-6, bins=4, level=0, divisions=1,
            depths=(8, 16, 32, 64), power=2., width_m=.001, *, refinement=1, fractions=None,
            thermal_quadrature=False, heat_substeps=1, theta=1., lump_bath=False,
            axial=False, timing=False, distance=False):
    if (type(bins) is not int or bins < 2 or bins % 2 or not 0 < width_m <= .01
            or not depths or any(type(d) is not int or d < 1 for d in depths)
            or not 0 < power < np.inf):
        raise ValueError("even bins per ms, positive depths, grading and covered width required")
    if type(refinement) is not int or refinement < 1:
        raise ValueError("positive lateral refinement required")
    knots = None
    axes = {}
    if fractions is not None:
        f = np.asarray(fractions, float)
        if (f.shape != (refinement+1,) or not np.isfinite(f).all() or f[0] != 0.
                or f[-1] != 1. or np.any(np.diff(f) <= 0.)):
            raise ValueError("increasing fractions from 0 to 1 for one mechanical cell required")
        # Repeat identical splits in both directions so every mechanical
        # cell diagonal remains a union of thermal triangle edges.
        knots = np.r_[((np.arange(divisions)[:, None]+f[:-1])/divisions).ravel(), 1.]
        axes = dict(y=knots, z=knots)
    if type(thermal_quadrature) is not bool:
        raise ValueError("thermal_quadrature must be boolean")
    if heat_substeps == "auto":
        if not axial or not lump_bath:
            raise ValueError("automatic sign planning requires axial conduction and lumped exchange")
    elif type(heat_substeps) is not int or heat_substeps < 1:
        raise ValueError("positive thermal substeps or auto required")
    if not 0 <= theta <= 1:
        raise ValueError("positive thermal substeps and conduction weight in [0,1] required")
    if type(lump_bath) is not bool:
        raise ValueError("lump_bath must be boolean")
    if type(axial) is not bool:
        raise ValueError("axial must be boolean")
    if type(timing) is not bool:
        raise ValueError("timing must be boolean")
    if type(distance) is not bool or (distance and not timing):
        raise ValueError("distance budgets require timing replay")
    rows = path(slide_first, travel_m, divisions)
    yz = rows[0]["yz_m"]
    n = divisions*refinement
    trace = mesh.solve([1, n, n], [.02, .01, .01], "shoe", axis_fractions=axes or None)
    face_ids = trace["node_sets"]["x+"]
    chart = dict(yz_m=np.array(trace["nodes_m"])[face_ids, 1:],
                 local_faces=np.searchsorted(face_ids, trace["faces"]["x+"]))
    sampled = _sample_history(rows, chart, divisions) if thermal_quadrature else None
    loads = np.zeros((3*bins, len(face_ids)))
    pressure = np.zeros((3*bins+1, len(yz)))
    index = 0
    for i, count in enumerate((bins//2, bins//2, bins, bins)):
        def deposit(point, energy):
            ids, weights = _weights(point, n, knots)
            loads[index:index+count, ids] += np.outer(energy, weights)

        if thermal_quadrature:
            loads[index:index+count] = pulse(sampled[:i+2], count, level)[0]
        else:
            original = pulse(rows[:i+2], count, level, sample=deposit)[0]
            if not np.allclose(original.sum(axis=1), loads[index:index+count].sum(axis=1),
                               atol=0., rtol=1e-12):
                raise RuntimeError("heat mapping mismatch")
        pressure[index:index+count+1] = np.linspace(rows[i]["signed_Pa"],
                                                    rows[i+1]["signed_Pa"], count+1)
        index += count
    source = mesh.solve([1, divisions, divisions], [.02, .01, .01], "shoe")
    old = source["node_sets"]["x+"]
    if not np.array_equal(np.array(source["nodes_m"])[old, 1:], yz):
        raise RuntimeError("mechanical chart mismatch")
    pressure = np.column_stack([pressure[:, ids] @ weights
                                for ids, weights in (_weights(point, divisions)
                                                     for point in chart["yz_m"])])

    def solve(d):
        grid = mesh.solve([d, n, n], [.02, .01, .01], "shoe",
                          axis_fractions={**axes, "x": 1-np.linspace(1., 0., d+1)**power})
        x, cells = np.array(grid["nodes_m"]), np.array(grid["tetrahedra"])
        ids = grid["node_sets"]["x+"]
        faces = grid["faces"]["x+"]
        if (not np.array_equal(x[ids, 1:], chart["yz_m"])
                or not np.array_equal(np.searchsorted(ids, faces), chart["local_faces"])):
            raise RuntimeError("mismatched contact chart")
        H, _, cap = assembly._conduction(x, cells, [0]*len(cells), np.array([10.]),
                                          [0., 1.], [1e6])
        difference = None
        if axial:
            edge = axial_conduction(x, cells, 10.)
            difference = float(abs((H-edge).data).max(initial=0.))
            H = edge
        plan = None
        if axial and lump_bath:
            envelope = np.zeros(len(x))
            envelope[ids] = pressure.max(axis=0)
            bound = np.asarray(operator(x, faces, envelope, .01).sum(axis=1)).ravel()
            plan = lumped_substeps(cap, H.diagonal(), bound, .001/bins, theta)
        steps = plan["substeps"] if heat_substeps == "auto" else heat_substeps
        ticks = bins*steps
        dt = .001/ticks
        rise = np.zeros(len(x))
        bath = 0.
        trace = []
        p = np.zeros((2, len(x)))
        minimum = np.inf
        witness = None
        failures = []
        peak = -np.inf
        left = (1-theta)*H
        right = diags(cap)+dt*theta*H

        support = np.zeros((len(loads), steps, len(ids)), bool) if timing else None

        def bath_operators(i):
            j, k = divmod(i, steps)
            t = np.array([[k], [k+1]])/steps
            p[:, ids] = (1-t)*pressure[j]+t*pressure[j+1]
            if timing:
                support[j, k] = _support(p[:, ids], chart["local_faces"])
            a, b = interval(x, faces, p[0], p[1], .01)
            if lump_bath:
                a, b = _lump(a), _lump(b)
            return a, b

        def matrices(i):
            a, b = bath_operators(i)
            return right+dt*b, diags(cap)-dt*(left+a)

        for i in range(3*ticks):
            j = i//steps
            a, b = bath_operators(i)
            lhs = right+dt*b
            signs = positivity(lhs, diags(cap)-dt*(left+a))
            if not signs["sufficient"] or np.any(loads[j] < 0):
                failures.append(dict(step=i+1, negative_source=bool(np.any(loads[j] < 0)), **signs))
            old = rise
            prior = a @ rise
            rhs = cap*rise-dt*(prior+left @ rise)
            rhs[ids] += loads[j]/steps
            rise = _sparse.factor(lhs, "check thermal storage")(rhs)
            if rise.min() < minimum:
                node = int(np.argmin(rise))
                minimum = float(rise[node])
                storage = cap[node]*(minimum-old[node])
                conduction = dt*(H @ ((1-theta)*old+theta*rise))[node]
                exchange = dt*(prior+b @ rise)[node]
                source_J = loads[j, ids.index(node)]/steps if node in ids else 0.
                witness = dict(node=node, position_m=x[node].tolist(), time_s=(i+1)*dt,
                               previous_K=float(old[node]), source_J=float(source_J),
                               stored_J=float(storage), conducted_out_J=float(conduction),
                               bath_J=float(exchange),
                               residual_J=float(storage+conduction+exchange-source_J))
            peak = max(peak, float(rise.max()))
            bath += float(dt*(prior+b @ rise).sum())
            if i >= 2*ticks-1:
                trace.append(_strip(dict(chart, nodes=ids, rise_K=rise), width_m))
        exposure = (.5*(trace[0]+trace[-1])+sum(trace[1:-1]))/ticks
        dual = None
        if timing:
            dual = _timing(loads, steps, ids, _strip_weights(chart, width_m), len(x), matrices,
                           chart["yz_m"] if distance else None, support)
            dual["uniform_defect_K"] = dual["uniform_K"]-exposure
        return dict(timing=dual, depth=d, top_layer_m=.02/d**power, exposure_K=exposure, end_K=trace[-1],
                    sign_plan=plan, thermal_steps_per_ms=ticks,
                    max_conduction_change_W_K=difference,
                    failed_sign_steps=len(failures), first_failed_sign=failures[0] if failures else None,
                    minimum_node=witness, min_K=minimum, peak_K=peak, bath_J=bath, stored_J=float(cap @ rise),
                    balance_defect_J=float(loads.sum()-bath-cap @ rise))

    return dict(slide_first=slide_first, travel_m=travel_m, bins=bins, level=level,
                divisions=divisions, refinement=refinement, power=power, width_m=width_m,
                fractions=None if fractions is None else f.tolist(),
                thermal_quadrature=thermal_quadrature, heat_substeps=heat_substeps, theta=theta,
                lump_bath=lump_bath, axial=axial,
                pair_exceeded=any(r["pair_exceeded"] for r in rows),
                stage_J=loads.reshape(3, -1).sum(axis=1).tolist(),
                cases=[solve(d) for d in depths])


if __name__ == "__main__":
    for first in (True, False):
        print(json.dumps(compare(first), allow_nan=False))

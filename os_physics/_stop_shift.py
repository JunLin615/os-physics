"""Control equilibrium error due to unilateral stop integration on a fixed mesh."""
import numpy as np
from scipy.sparse import block_diag, csr_matrix, diags, vstack

from ._sparse import factor
from ._stops import _samples
from .stop_bounds import _bernstein, _midpoints, _path_matrices, solve as face_bounds


def _row(terms, size):
    if not isinstance(terms, list) or not terms:
        raise ValueError("nonempty list of [dof, weight] terms required")
    row = np.zeros(size)
    for term in terms:
        if (not isinstance(term, list) or len(term) != 2 or type(term[0]) is not int
                or not 0 <= term[0] < size or type(term[1]) not in (float, int)
                or not np.isfinite(term[1])):
            raise ValueError("expected [zero-based displacement dof, finite weight]")
        row[term[0]] += term[1]
    return row


def estimate(x, cells, edges, stiffness, load, u, tangent, stops, faces, observations, depth, segments, gap_errors,
             stiffness_errors=None, support=None):
    """Use the coercive elastic part and monotonicity of the exact contact force."""
    h = tangent.T @ stiffness @ tangent
    residual = tangent.T @ (stiffness @ u-load)
    bilateral = [g for g in stops if "gap_m" not in g]
    if bilateral:
        b, area, _, patches = _samples(bilateral, x, cells, edges, len(u))
        d = b @ u
        for section, _, k, rest, _ in patches:
            d[section] -= rest
            area[section] *= k
        projection = b @ tangent
        residual += projection.T @ (area*d)
        h += projection.T @ diags(area) @ projection
    if h.shape[0]:
        solve = factor(.5*(h+h.T), "positive definite detached stiffness required for stop shift")

    if support is not None and h.shape[0]:
        # Extend the prescribed mode by detached elastic equilibrium.
        rhs = tangent.T @ (stiffness @ support)
        if bilateral:
            rhs += projection.T @ (area*(b @ support))
        support = support-tangent @ solve(rhs)

    def dual(v):
        value = v @ solve(v) if len(v) else 0.
        if not 0 <= value < np.inf:
            raise ArithmeticError("invalid elastic dual norm")
        return np.sqrt(value)

    mids = {tuple(pair): i for i, pair in enumerate(edges or (), len(x))}
    def trace(face, normal, mapping=tangent):
        ids = list(face)
        if mids:
            ids.extend(mids[tuple(sorted((a, b)))] for a, b in zip(face, face[1:]+face[:1]))
        rows = np.array([normal @ mapping[3*i:3*i+3] for i in ids])
        if not mids:
            rows = np.vstack((rows, .5*(rows+np.roll(rows, -1, axis=0))))
        return rows

    allowance = 0.
    errors = stiffness_errors or [0.]*len(stops)
    variations = []
    source = iter(faces)
    for stop, error in zip(stops, errors):
        if "gap_m" not in stop:
            continue
        variation = np.zeros_like(residual)
        for _ in stop["faces"]:
            face, normal, values, missed, _, _ = next(source)
            rows = trace(face, normal)
            force = values @ rows
            residual += force
            if error:
                variation += error*force
            if missed:
                # Quadratic Bernstein rows bound the dual norm at every point.
                allowance += (1+error)*missed*max(map(dual, _bernstein(rows)))
        if error:
            variations.append(variation)
    stiffness_bound = sum(map(dual, variations), 0.)
    size = dual(residual)
    # A full face needs only degree-four quadrature, even for a moving P2 cut.
    groups = [{key: stop[key] for key in ("faces", "normal", "gap_m", "stiffness_N_m3")}
              for stop in stops if "gap_m" in stop]
    b, area, _, patches = _samples(groups, x, cells, edges, len(u))
    unilateral = [e for stop, e in zip(stops, errors) if "gap_m" in stop]
    for (section, _, k, _, _), error in zip(patches, unilateral, strict=True):
        area[section] *= k*(1+error)
    z = b @ tangent
    if h.shape[0]:
        closed = h+z.T @ diags(area) @ z
        invert = factor(.5*(closed+closed.T), "ill-conditioned fully closed stiffness")
    else:
        solve = invert = lambda v: v.copy()

    def compliance(v):
        detached = solve(v)
        seated = invert(v)
        difference = detached-seated
        # Evaluate v'*(H^-1 - (H+F)^-1)*v without subtracting two large energies.
        norm2 = difference @ (h @ difference)+area @ ((z @ seated)**2)
        if not 0 <= norm2 < np.inf:
            raise ArithmeticError("invalid compliance difference")
        return .5*(detached+seated), np.sqrt(norm2)

    maps, lower, upper = [], [], []
    if gap_errors is None:
        gap_errors = [0.]*len(stops)
    # Completing the square in the contact seminorm gives one half of
    # the square root of the gap quadratic form as an elastic allowance.
    full_gap = 0.
    for spec, error, relative in zip(stops, gap_errors, errors):
        if error:
            for face in spec["faces"]:
                x0, x1, x2 = x[face]
                full_gap += .5*np.linalg.norm(np.cross(x1-x0, x2-x0))*spec["stiffness_N_m3"]*error**2*(1+relative)
    gap_bound = .5*np.sqrt(full_gap)
    support_bound = .5*np.sqrt(area @ ((b @ support)**2)) if support is not None else 0.
    support_traces = []
    partial_gap = []
    indices = []

    def report(compliance, gap, lift, collect=False, response=None, coupled=None):
        correction, spread = compliance(residual)
        extra = allowance+gap+stiffness_bound+lift
        # Scale each stop's nominal contact load before changing penetration.
        responses = [compliance(v) for v in variations]
        def half_width(g, index=None, direct=0.):
            gain = dual(g)
            deviation = compliance(g)[1]
            shift = gain*gap+(gap_errors[index] if index is not None else 0.)
            if response is not None:
                shift = min(shift, response(g, deviation, index))
            effect = gain*lift+abs(direct)
            if coupled is not None:
                motion, width = coupled
                effect = min(effect, abs(direct+g @ motion)+.5*width*deviation)
            stiffness_shift = sum(abs(g @ midpoint)+.5*width*deviation for midpoint, width in responses)
            return .5*spread*deviation+gain*allowance+shift+effect+min(gain*stiffness_bound, stiffness_shift)

        readings = {}
        for name, terms in observations.items():
            if not isinstance(name, str) or not name:
                raise ValueError("stop observation names must be nonempty strings")
            row = _row(terms, len(u))
            value = row @ u
            g = tangent.T @ row
            gain = dual(g)
            direct = row @ support if support is not None else 0.
            radius = gain*(size+extra)+abs(direct)
            center = value-g @ correction
            half = half_width(g, direct=direct)
            readings[name] = dict(computed_m=float(value), radius_m=float(radius),
                                  interval_m=[float(value-radius), float(value+radius)],
                                  secant_m=[float(center-half), float(center+half)])
        # Propagate simultaneous Bernstein coefficient ranges, whose basis
        # functions are nonnegative, then recover the midpoint samples.
        source = iter(faces)
        equilibrium = []
        for index, stop in enumerate(stops):
            if "gap_m" not in stop:
                continue
            sums = np.zeros((3, 2))
            for _ in stop["faces"]:
                face, normal, _, _, p, area_m2 = next(source)
                rows = trace(face, normal)
                center = p-rows @ correction
                direct = np.zeros(6) if support is None else trace(face, normal, support[:, None]).ravel()
                limits = np.array([half_width(g, index, value)
                                   for g, value in zip(_bernstein(rows), _bernstein(direct))])
                if collect:
                    # The true equilibrium lies inside the first pass controls.
                    scale = area_m2*stop["stiffness_N_m3"]
                    low, high = _path_matrices(p, center, limits, scale, depth, segments)
                    low *= 1-errors[index]
                    high *= 1+errors[index]
                    partial_gap.append(gap_errors[index]**2*high.sum())
                    if support is not None:
                        support_traces.append(direct)
                    indices.append(index)
                    maps.append(csr_matrix(rows))
                    lower.append(csr_matrix(low))
                    upper.append(csr_matrix(high))
                limits = _midpoints(limits)
                for j, field in enumerate((center-limits, center+limits)):
                    k = stop["stiffness_N_m3"]*(1+(2*j-1)*errors[index])
                    estimate_face = face_bounds(area_m2, field, k, depth)
                    sums[:, j] += [estimate_face[key][j] for key in
                                   ("active_area_m2", "compression_N", "energy_J")]
            equilibrium.append(dict(stop=index, active_area_m2=sums[0].tolist(),
                                    normal_force_N=(-sums[1, ::-1]).tolist(), energy_J=sums[2].tolist()))
        data = dict(readings=readings, equilibrium=equilibrium, gap_allowance_sqrtJ=float(gap))
        if support is not None:
            data["support_allowance_sqrtJ"] = float(lift)
        return data

    result = report(compliance, gap_bound, support_bound, collect=segments is not None)
    result.update(residual_sqrtJ=float(size), strip_allowance_sqrtJ=float(allowance),
                  bound_sqrtJ=float(size+allowance+gap_bound+stiffness_bound+support_bound))
    if stiffness_errors is not None:
        result["stiffness_allowance_sqrtJ"] = float(stiffness_bound)
    if segments is not None:
        result["segments"] = segments
        try:
            refined, transfer = _local_compliance(h, vstack(maps), lower, upper)
            local_gap = .5*np.sqrt(sum(partial_gap))
            lift_energy = sum(v @ (a @ v) for v, a in zip(support_traces, upper))
            if not 0 <= lift_energy < np.inf:
                raise ArithmeticError("unresolved support displacement energy")
            local_lift = .5*np.sqrt(lift_energy)
            result["local"] = report(refined, local_gap, local_lift)
        except (ArithmeticError, ValueError) as exc:
            result["local"] = dict(unresolved=str(exc))
        else:
            if any(gap_errors) or support is not None:
                try:
                    response = _gap_response(indices, gap_errors, transfer)
                    # The lift adds to penetration, opposite to gap opening.
                    coupled = transfer(-np.concatenate(support_traces)) if support is not None else None
                    result["shared"] = report(refined, local_gap, local_lift, response=response, coupled=coupled)
                except ArithmeticError as exc:
                    result["shared"] = dict(unresolved=str(exc))
    return result


def _local_compliance(h, trace, lower, upper):
    """Bound compliance by two integrated intermediate active-set stiffnesses."""
    if not h.shape[0]:
        return (lambda v: (v.copy(), 0.)), (lambda d: (np.empty(0), 0.))
    bottom, top = (block_diag(blocks, format="csr") for blocks in (lower, upper))
    low = h+trace.T @ bottom @ trace
    high = h+trace.T @ top @ trace
    solve = factor(.5*(low+low.T), "invalid lower secant stiffness")
    invert = factor(.5*(high+high.T), "invalid upper secant stiffness")
    strip = top-bottom

    def compliance(v):
        left, right = solve(v), invert(v)
        difference = left-right
        field = trace @ right
        norm2 = difference @ (low @ difference)+field @ (strip @ field)
        if not 0 <= norm2 < np.inf:
            raise ArithmeticError("unresolved local compliance difference")
        return .5*(left+right), np.sqrt(norm2)

    def transfer(d):
        left = solve(trace.T @ (bottom @ d))
        right = invert(trace.T @ (top @ d))
        difference = left-right
        field = trace @ right-d
        # Difference of minimized quadratic energies, before the factor 1/2.
        norm2 = difference @ (low @ difference)+field @ (strip @ field)
        if not 0 <= norm2 < np.inf:
            raise ArithmeticError("unresolved gap energy difference")
        return .5*(left+right), np.sqrt(norm2)
    return compliance, transfer


def _gap_response(indices, gap_errors, transfer):
    """One uncertain offset shared across all faces in each stop."""
    mapping = np.repeat(indices, 6)
    terms = []
    for i, limit in enumerate(gap_errors):
        if limit:
            motion, width = transfer(limit*(mapping == i))
            terms.append((i, limit, motion, width))

    def bound(g, deviation, index):
        # Apply quadratic form ordering to the joint observation and gap
        # variables, then sum absolute bounds for independent stop offsets.
        return sum(abs(g @ motion-(limit if index == i else 0.))+.5*width*deviation
                   for i, limit, motion, width in terms)
    return bound

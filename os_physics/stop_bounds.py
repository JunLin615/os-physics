"""Bounds for a unilateral linear spring density on a flat P2 triangle."""
import numpy as np


def _positive(values):
    """Area fraction of a triangle where a linear interpolant is strictly positive."""
    a, b, c = np.sort(values, axis=-1).T
    fraction = np.zeros_like(c, float)
    fraction[a >= 0] = 1.
    fraction[c <= 0] = 0.
    small = (a < 0) & (b <= 0) & (c > 0)
    x, y, z = a[small], b[small], c[small]
    fraction[small] = z/(z-x)*(z/(z-y))
    large = (a < 0) & (b > 0)
    x, y, z = a[large], b[large], c[large]
    fraction[large] = 1.-x/(x-y)*(x/(x-z))
    return fraction


def _children():
    eye = np.eye(3)
    a, b, c = eye
    ab, ac, bc = (a+b)/2, (a+c)/2, (b+c)/2
    return np.array([[a, ab, ac], [ab, b, bc], [ac, bc, c], [ab, bc, ac]])


def gram(shapes, fractions):
    """Sum triangle averages of the shape outer product with signed area factors."""
    q, w = np.polynomial.legendre.leggauss(3)
    u, v = np.meshgrid(.5*(q+1), .5*(q+1))
    weights = (.5*u*np.outer(w, w)).ravel()
    b = np.stack([1-u, u*(1-v), u*v], axis=-1).reshape(-1, 3)
    products = (b[:, :, None]*b[:, None, :]).reshape(9, 9)
    n = shapes.shape[-1]
    values = (products @ shapes.reshape(-1, 9, n)).reshape(-1, n)
    return (values.T*(fractions[:, None]*weights).ravel()) @ values


def clip(shapes, vertices):
    """Integrate over the positive side of an affine field on each triangle."""
    order = vertices.argsort(axis=1)
    a, b, c = np.sort(vertices, axis=1).T
    full = (b > 0) | ((a >= 0) & (c > 0))
    result = gram(shapes[full], np.ones(full.sum()))
    mixed = (a < 0) & (c > 0)
    # One positive corner adds a triangle. Two subtract a negative corner.
    rows = np.where((b > 0)[:, None], order, order[:, ::-1])[mixed]
    unit = np.eye(3)[rows]
    values = np.take_along_axis(vertices[mixed], rows, axis=1)
    ratios = values[:, :1]/(values[:, :1]-values[:, 1:])
    cut = unit.copy()
    cut[:, 1:] = unit[:, :1]+ratios[:, :, None]*(unit[:, 1:]-unit[:, :1])
    mapped = cut[:, None] @ shapes[mixed].transpose(0, 3, 1, 2) @ cut[:, None].transpose(0, 1, 3, 2)
    signed = np.where(b[mixed] > 0, -1., 1.)*ratios.prod(axis=1)
    return result+gram(mapped.transpose(0, 2, 3, 1), signed)


def matrix_bounds(shapes, grid, scale, depth):
    """Integrate positive-region shape products on equal-area triangles."""
    resolved = np.zeros((grid.size, grid.size))
    children = _children()
    for level in range(depth+1):
        blocks = shapes @ grid.ravel()
        full = (blocks.min(axis=(1, 2)) >= 0.) & (blocks.max(axis=(1, 2)) > 0.)
        resolved += scale*gram(shapes[full], np.ones(full.sum()))
        mixed = ~full & (blocks.max(axis=(1, 2)) > 0.)
        shapes = shapes[mixed]
        if not len(shapes):
            return resolved, resolved, 0.
        if level == depth:
            v = blocks[mixed].diagonal(axis1=1, axis2=2)
            defect = blocks[mixed]-.5*(v[:, :, None]+v[:, None, :])
            guard = (2/3)*abs(defect).max(axis=(1, 2))[:, None]
            lower, upper = v-guard, v+guard
            # On the unresolved strip the true positive part is at most 2*guard.
            missed = scale*(2*guard[:, 0] @ (_positive(upper)-_positive(lower)))
            return resolved+scale*clip(shapes, lower), resolved+scale*clip(shapes, upper), missed
        sub = children[:, None] @ shapes.transpose(0, 3, 1, 2)[:, None] @ children[:, None].transpose(0, 1, 3, 2)
        shapes = sub.reshape(-1, grid.size, 3, 3).transpose(0, 2, 3, 1)
        scale *= .25


def _basis():
    """P2 Lagrange shapes in Bernstein form, vertices then edges 01, 12, 20."""
    shapes = np.zeros((1, 3, 3, 6))
    for i in range(3):
        shapes[0, i, i, i] = 1.
        j = (i+1)%3
        shapes[0, i, j, [i, j, i+3]] = [-.5, -.5, 2.]
        shapes[0, j, i] = shapes[0, i, j]
    return shapes


def _uncertain(area, p, stiffness, depth, errors, gap):
    # On each midpoint child the sign of every shape is fixed.
    # Use the parent basis for all cuts so the local envelope is again P2.
    basis = _basis().transpose(0, 3, 1, 2)
    children = _children()
    result = dict(active_area_m2=[], compression_N=[], energy_J=[])
    for side, sign in enumerate((-1., 1.)):
        size = force = energy = 0.
        for child in children:
            mapped = child @ basis @ child.T
            signs = np.sign(mapped.sum(axis=(2, 3))[0])
            values = p+sign*(gap+signs*errors)
            low, high, missed = matrix_bounds(mapped.transpose(0, 2, 3, 1), values,
                                               .25*area*stiffness, depth)
            matrix = (low, high)[side]
            size += matrix.sum()/stiffness
            force += (low @ values).sum()+side*missed
            energy += .5*values @ matrix @ values
        result["active_area_m2"].append(float(size))
        result["compression_N"].append(float(force))
        result["energy_J"].append(float(energy))
    return result


def _validate(area_m2, p, stiffness_N_m3, depth):
    if p.shape != (6,) or not np.isfinite(p).all():
        raise ValueError("finite signed penetrations in metres at vertices 0,1,2 then midpoints 01,12,20 required")
    if (any(isinstance(x, bool) or not np.isscalar(x) or not 0 < x < np.inf
            for x in (area_m2, stiffness_N_m3)) or type(depth) is not int or depth < 0):
        raise ValueError("positive finite area and stiffness density and nonnegative integer depth required")
    scale = area_m2*stiffness_N_m3
    if not 0 < scale < np.inf:
        raise ValueError("unrepresentable integrated stiffness")
    return scale


def solve(area_m2, penetration_m, stiffness_N_m3, depth=4, *, node_error_m=None, gap_error_m=0.,
          end_m=None, segments=None, velocity_m_s=None, velocity_error_m_s=None):
    """Positive penetration closes the stop. Input order 0, 1, 2, 01, 12, 20."""
    p = np.asarray(penetration_m, float)
    scale = _validate(area_m2, p, stiffness_N_m3, depth)
    low, high, missed = matrix_bounds(_basis(), p, scale, depth)
    area = [float(x.sum()/stiffness_N_m3) for x in (low, high)]
    energy = [float(.5*p @ x @ p) for x in (low, high)]
    load = float((low @ p).sum())
    result = dict(area_m2=area_m2, depth=depth, active_area_m2=area,
                  compression_N=[load, load+float(missed)], energy_J=energy)
    if (not np.isscalar(gap_error_m) or isinstance(gap_error_m, bool)
            or not 0 <= gap_error_m < np.inf):
        raise ValueError("finite nonnegative common gap error required")
    errors = np.zeros(6) if node_error_m is None else np.asarray(node_error_m, float)
    if node_error_m is not None or gap_error_m:
        if errors.shape != (6,) or not np.isfinite(errors).all() or np.any(errors < 0.):
            raise ValueError("six finite nonnegative nodal error limits required")
        result["uncertainty"] = _uncertain(area_m2, p, stiffness_N_m3, depth, errors, gap_error_m)
    if velocity_m_s is not None:
        velocity = np.asarray(velocity_m_s, float)
        dv = np.zeros(6) if velocity_error_m_s is None else np.asarray(velocity_error_m_s, float)
        if (velocity.shape != (6,) or not np.isfinite(velocity).all() or dv.shape != (6,)
                or not np.isfinite(dv).all() or np.any(dv < 0)):
            raise ValueError("six finite signed penetration velocities and nonnegative velocity errors required")
        result["rates"] = _rates(p, velocity, scale, depth, errors, gap_error_m, dv)
    elif velocity_error_m_s is not None:
        raise ValueError("velocity errors require velocity_m_s")
    if np.any(p):
        result["tangent_N_m"] = dict(lower=low.tolist(), upper=high.tolist())
    else:
        result["tangent_unresolved"] = "zero penetration over entire face, no unique tangent"
    if end_m is not None:
        result["secant"] = secant(area_m2, p, end_m, stiffness_N_m3, depth,
                                   8 if segments is None else segments)
    elif segments is not None:
        raise ValueError("segments requires an end_m field")
    return result


def _audit(x, fields, stop, depth, faces=None):
    """Reintegrate the validated computed solid trace on its original faces."""
    displacement = np.asarray(fields["displacement_m"])
    mids = {tuple(sorted(edge)): u for edge, u in
            zip(fields.get("mid_edges", ()), fields.get("mid_displacement_m", ()), strict=True)}
    normal = np.array(stop["normal"], float)
    normal /= np.linalg.norm(normal)
    area = np.zeros(2)
    force = np.zeros(2)
    energy = np.zeros(2)
    moment = np.zeros((2, 3))
    for face in stop["faces"]:
        xyz = x[face]
        a, b, c = xyz
        size = np.linalg.norm(np.cross(b-a, c-a))/2
        values = displacement[face]
        if mids:
            edge_values = [mids[tuple(sorted((i, j)))] for i, j in zip(face, face[1:]+face[:1])]
        else:
            edge_values = .5*(values+np.roll(values, -1, axis=0))
        p = np.vstack((values, edge_values)) @ normal-stop["gap_m"]
        stiffness = stop["stiffness_N_m3"]
        low, high, missed = matrix_bounds(_basis(), p, size*stiffness, depth)
        area += np.array([low.sum(), high.sum()])/stiffness
        energy += .5*np.array([p @ low @ p, p @ high @ p])
        load = low @ p
        if faces is not None:
            faces.append((face, normal, load, missed, p, size))
        force += [load.sum(), load.sum()+missed]
        # Moment per unit pressure is affine on each reference triangle.
        arms = np.cross(xyz, -normal)
        moment += load @ np.vstack((arms, .5*(arms+np.roll(arms, -1, axis=0))))
        moment[0] += missed*np.minimum(0., arms.min(axis=0))
        moment[1] += missed*np.maximum(0., arms.max(axis=0))
    return dict(depth=depth, active_area_m2=area.tolist(), energy_J=energy.tolist(),
                normal_force_N=(-force[::-1]).tolist(), moment_Nm=moment.tolist(),
                force_N=np.sort(-force[:, None]*normal, axis=0).tolist())


def _bernstein(values):
    vertices = values[:3]
    controls = 2*values[3:]-.5*(vertices+np.roll(vertices, -1, axis=0))
    return np.vstack((vertices, controls)) if values.ndim > 1 else np.r_[vertices, controls]


def _midpoints(controls):
    v = controls[:3]
    return np.r_[v, .5*controls[3:]+.25*(v+np.roll(v, -1))]


def _path_matrices(start, end, radius, scale, depth, segments):
    """The radius is on the six endpoint Bernstein controls, not nodal samples."""
    initial = _bernstein(start)
    change = _bernstein(end-start)
    result = np.zeros((2, 6, 6))
    for i in range(segments):
        a, b = i/segments, (i+1)/segments
        # Enclose every intermediate active set in the segment.
        bottom = initial+np.minimum(a*(change-radius), b*(change-radius))
        top = initial+np.maximum(a*(change+radius), b*(change+radius))
        for j, field in enumerate((bottom, top)):
            result[j] += matrix_bounds(_basis(), _midpoints(field), scale/segments, depth)[j]
    return result


def secant(area_m2, start_m, end_m, stiffness_N_m3, depth=4, segments=8):
    """Bracket the average tangent on the straight path between two P2 fields."""
    if type(segments) is not int or segments < 1:
        raise ValueError("positive number of path segments required")
    start, end = (np.asarray(v, float) for v in (start_m, end_m))
    for p in (start, end):
        _validate(area_m2, p, stiffness_N_m3, depth)
    if not (np.any(start) or np.any(end)):
        raise ValueError("identically zero path has no unique tangent")
    low, high = _path_matrices(start, end, np.zeros(6), area_m2*stiffness_N_m3, depth, segments)
    delta = end-start
    return dict(lower_N_m=low.tolist(), upper_N_m=high.tolist(),
                force_change_dot_motion_J=[float(delta @ matrix @ delta) for matrix in (low, high)])


def _rates(p, velocity, scale, depth, errors, gap, dv):
    """Enclose right derivatives of compression and stored energy."""
    rate, power = np.zeros(2), np.zeros(2)
    basis = _basis().transpose(0, 3, 1, 2)
    for child in _children():
        mapped = child @ basis @ child.T
        shapes = mapped.transpose(0, 2, 3, 1)
        signs = np.sign(mapped.sum(axis=(2, 3))[0])
        minus, plus = p-(gap+signs*errors), p+(gap+signs*errors)
        speeds = (velocity-signs*dv, velocity+signs*dv)
        if not np.any(p) and not gap and not errors.any():
            # The whole triangle is exactly at the kink. For a forward
            # step only positive velocity contributes to force rate.
            for j, speed in enumerate(speeds):
                matrix, _, strip = matrix_bounds(shapes, speed, .25*scale, depth)
                rate[j] += (matrix @ speed).sum()+j*strip
            continue
        low = matrix_bounds(shapes, minus, .25*scale, depth)[0]
        base_force = (low @ minus).sum()
        upper_cut, high, missed = matrix_bounds(shapes, plus, .25*scale, depth)
        # Possible activation at exactly zero must be included. Other
        # nonzero quadratic fields vanish only on sets of zero area.
        upper_area = .25*scale if not np.any(shapes @ plus) else high.sum()
        extra_area = max(0., upper_area-low.sum())
        extra_force = max(0., (upper_cut @ plus).sum()+missed-base_force)
        for i, speed in enumerate(speeds):
            controls = shapes @ speed
            extreme = min(0., controls.min()) if i == 0 else max(0., controls.max())
            # First integrate on the guaranteed cut, then allow the
            # remaining nonnegative indicator and pressure separately.
            rate[i] += (low @ speed).sum()+extreme*extra_area
            power[i] += speed @ low @ minus+extreme*extra_force
    return dict(compression_N_s=rate.tolist(), stored_power_W=power.tolist())

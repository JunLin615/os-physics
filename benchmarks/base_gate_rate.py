"""Duration perturbations of centered gates measured on the trigger clock."""
import numpy as np

from os_physics.polynomial_exposure import _basis


def perturbation(knots, primitive, centers, width, epsilon, guard_rad_s, *, extra_end_s=0.):
    """Bound a fractional width change on a continuous piecewise primitive."""
    if not (0 < width < np.inf and 0 <= epsilon < 1 and 0 <= guard_rad_s < np.inf
            and 0 <= extra_end_s < np.inf):
        raise ValueError("check gate width, rate and primitive coefficient guard")
    a, b = np.asarray(centers)+np.array([-1, 1])*(width*(1+epsilon)/2+extra_end_s)
    if not knots[0] <= a < b <= knots[-1]:
        raise ValueError("gate exceeds history")
    # Include complete dense steps. Short clipped steps could inflate
    # derivative guards or lose distinct interpolation nodes.
    mask = (knots[1:] >= a) & (knots[:-1] <= b)
    h = np.diff(knots)[mask, None]
    nodes = (1-np.cos(np.arange(8)*np.pi/7))/2
    grid = knots[:-1][mask, None]+h*nodes
    grid[:, -1] = knots[1:][mask]
    if np.any(np.diff(grid, axis=1) <= 0):
        raise ValueError("step too short for polynomial comparison")
    coeff = primitive(grid.ravel()).reshape(grid.shape) @ np.linalg.inv(_basis(nodes, 7)).T
    slope = 7*np.diff(coeff, axis=1)/h
    curvature = 6*np.diff(slope, axis=1)/h
    error = 14*guard_rad_s/h[:, 0]
    jumps = np.sum(abs(slope[1:, 0]-slope[:-1, -1])+error[1:]+error[:-1])
    extra = 168*guard_rad_s/h**2
    span = (curvature+extra).max()-(curvature-extra).min()
    # Integrating u*J''(t+wu) over [-1/2,1/2] cancels any constant
    # curvature. Moving joins of J' add at most |jump|/(2w) each.
    allowance = epsilon*width*span/8-np.log1p(-epsilon)*jumps/2
    # Extending or removing one end mixes the previous mean and a
    # strip mean. Their difference is bounded by the range of J'.
    slope_span = (slope+error[:, None]).max()-(slope-error[:, None]).min()
    end_allowance = extra_end_s*slope_span/(width*(1-epsilon))
    allowance += end_allowance
    if not np.isfinite(allowance):
        raise ArithmeticError("nonfinite duration allowance")
    return dict(panels=len(h), slope_jump_rad=float(jumps), curvature_span_rad_s=float(span),
                allowance_rad=float(allowance), extra_end_s=float(extra_end_s),
                end_allowance_rad=float(end_allowance))


def gate_ends(index, center, width, rates_ppm):
    """Map a nominal gate relative to its already mapped trigger."""
    if index not in (0, 1) or not 0 < width < .010:
        raise ValueError("need channel 0 or 1 and nominal width under 10 ms")
    x, y, z = rates_ppm
    half = width*(1+y*1e-6)/2
    start, stop = center-half, center+half
    if index == 0:
        start -= max(0., width/2-.0005)*(x-y)*1e-6
    else:
        stop += max(0., width/2-.0035)*(z-y)*1e-6
    return np.array([start, stop])


def reference_gates(widths, ppm, interval, first_ppm=None):
    """Use midpoint y and the nearest feasible x to its bin center."""
    low, high = interval
    if not -ppm <= low < high <= ppm < 1.e6:
        raise ValueError("invalid rate bin")
    y, radius = (low+high)*.5e-6, (high-low)*.5e-6
    tails = np.maximum(0., widths/2-[.0005, .0035])
    left, right = (-ppm, ppm) if first_ppm is None else first_ppm
    x = np.clip((left+right)*.5e-6, -2*(ppm*1e-6+y), 2*(ppm*1e-6-y))
    dx = max(x-left*1e-6, right*1e-6-x)
    correction = tails*[x-y, -x/2-2*y]
    reference = widths*(1+y)+correction
    shift = correction*[-.5, .5]
    # Differences in x-y and z-y from the representative clock.
    # z=-x/2-y, so the second tail involves only half the x error.
    extra = tails*np.array([dx+radius, dx/2+2*radius])
    return reference, shift, widths*radius/reference, extra


def follow_rate(report, histories, widths, guard_rad_s, *, rate_interval=None, cross=False,
                first_ppm=None):
    """Reuse feasible clock witnesses, bound missed extrema by width sensitivity."""
    if not cross and np.any(widths > [.001, .007]):
        raise ValueError("both nominal gates must lie inside the 6-18 ms rate segment")
    vertices = np.array(report["vertices_s"])
    if rate_interval is None:
        reference = widths
        shift = np.zeros(2)
        epsilon = np.full(2, report["ppm"]*1e-6)
        extra = np.maximum(0., widths/2-[.0005, .0035])*2e-6*report["ppm"]
    else:
        reference, shift, epsilon, extra = reference_gates(widths, report["ppm"], rate_interval, first_ppm)
    rows = []
    for i, (history, t) in enumerate(zip(histories, vertices.T, strict=True)):
        centers = np.array([t.min(), t.max()])+shift[i]
        rows.append(perturbation(*history, centers, reference[i], epsilon[i], guard_rad_s,
                                 extra_end_s=extra[i]))
        rows[-1].update(reference_width_s=reference[i], reference_shift_s=shift[i])
    total = sum(r["allowance_rad"] for r in rows)
    result = dict(channels=rows, allowance_rad=total, guard_rad_s=guard_rad_s)
    for name in ("minimum", "maximum"):
        row = report[name]
        ends = [gate_ends(i, t, widths[i], row["rates_ppm"])
                for i, t in enumerate(row["samples_s"])]
        gates = [b-a for a, b in ends]
        values = []
        for (_, integral), w, pair in zip(histories, gates, ends, strict=True):
            left, right = integral(pair)
            values.append((right-left)/w)
        result[name] = dict(witness_rad=float(values[0]-values[1]), widths_s=gates,
                            endpoints_s=np.asarray(ends).tolist())
        # Two independent clocks need not use the same rate interval.
        prefixes = ("", "independent_") if rate_interval is None else ("",)
        for prefix in prefixes:
            field = prefix+"range_rad"
            lo, hi = row[field]
            result[name][field] = [lo-total, hi+total]
    return result

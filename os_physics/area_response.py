"""Finite rectangular sensor on an axis-aligned tensor grid."""
import numpy as np


def _axis(lo, hi, edges):
    edges = np.asarray(edges, float)
    if (edges.ndim != 1 or edges.size < 2 or not np.isfinite(edges).all()
            or np.any(np.diff(edges) <= 0) or not edges[0] <= lo < hi <= edges[-1]):
        raise ValueError("use increasing finite grid lines spanning the sensor")
    cuts = np.r_[lo, edges[(edges > lo) & (edges < hi)], hi]
    half = np.diff(cuts)/2
    nodes = (cuts[:-1, None]+half[:, None]*(1+np.array([-1, 1])/np.sqrt(3))).ravel()
    fraction = (nodes-lo)/(hi-lo)
    weight = 2*np.repeat(half/(hi-lo), 2)
    return nodes, weight[:, None]*np.column_stack((1-fraction, fraction))


def normalized_corners(corners):
    """Normalize four corner sensitivities to unit sum."""
    gains = np.asarray(corners, float)
    if (gains.shape != (4,) or not np.isfinite(gains).all()
            or gains.min() < 0 or gains.max() == 0):
        raise ValueError("use four nonnegative finite gains with positive sum")
    gains = gains/gains.max()
    return gains/gains.sum()


def area_basis(bounds_m, x_edges_m, y_edges_m):
    """Return xy points and one normalized quadrature row per active corner."""
    a, b, c, d = bounds_m
    x, wx = _axis(a, b, x_edges_m)
    y, wy = _axis(c, d, y_edges_m)
    points = np.column_stack((np.repeat(x, len(y)), np.tile(y, len(x))))
    return points, np.kron(wx.T, wy.T)[[0, 2, 1, 3]]


def area_response(bounds_m, x_edges_m, y_edges_m, corners=(1., 1., 1., 1.)):
    """Return xy points (m) and normalized weights for a bilinear sensitivity.

    Bounds are xmin, xmax, ymin, ymax. Corner gains in increasing x within
    each y row. Exact for piecewise biquadratic fields on affine rectangles.
    """
    points, weights = area_basis(bounds_m, x_edges_m, y_edges_m)
    return points, normalized_corners(corners) @ weights


def _nodal(lo, hi, edges, order):
    """Integrate the element basis against either end of the sensitivity ramp."""
    x, w = _axis(lo, hi, edges)
    edges = np.asarray(edges, float)
    cell = np.searchsorted(edges, x, side="right")-1
    if np.any(cell<0) or np.any(cell>=len(edges)-1):
        raise ValueError("quadrature nodes unresolved at this coordinate scale")
    u = (x-edges[cell])/(edges[cell+1]-edges[cell])
    rows = np.zeros((2, order*(len(edges)-1)+1))
    shape = (1-u, u) if order==1 else ((1-u)*(1-2*u), 4*u*(1-u), u*(2*u-1))
    for j, value in enumerate(shape):
        np.add.at(rows.T, order*cell+j, w*value[:, None])
    return rows


def history(*, frame, times_s, x_edges_m, y_edges_m, displacement_m, sensors, order=1, frequencies_Hz=None):
    """Exposure means and temporal RMS of signed out-of-plane footprint motion."""
    t = np.asarray(times_s, float)
    field = np.asarray(displacement_m, float)
    if (not isinstance(frame, str) or not frame.strip() or type(order) is not int or
            order not in (1, 2) or not isinstance(sensors, list) or not sensors):
        raise ValueError("provide frame, order 1 or 2 and a nonempty sensor list")
    if t.ndim!=1 or t.size<2 or not np.isfinite(t).all() or np.any(np.diff(t)<=0):
        raise ValueError("finite increasing sample times required")
    expected = (len(t), order*(len(y_edges_m)-1)+1, order*(len(x_edges_m)-1)+1)
    if field.shape!=expected or not np.isfinite(field).all():
        raise ValueError("need finite displacements indexed by time, y, x including midside nodes")
    results = []
    for sensor in sensors:
        a,b,c,d = sensor["bounds_m"]
        wx = _nodal(a,b,x_edges_m,order)
        wy = _nodal(c,d,y_edges_m,order)
        gains = normalized_corners(sensor.get("corners", [1.]*4))
        weights = wy.T @ gains.reshape(2,2) @ wx
        motion = np.einsum("tyx,yx->t", field, weights)
        start,end = sensor["window_s"]
        if not t[0]<=start<end<=t[-1]:
            raise ValueError("require a positive window inside recorded times")
        knots = np.r_[start, t[(start<t)&(t<end)], end]
        y = np.interp(knots,t,motion)
        fraction = np.diff(knots)/(end-start)
        mean = fraction @ ((y[1:]+y[:-1])/2)
        u,v = y[:-1]-mean, y[1:]-mean
        # Integrated square of each centered linear segment.
        variance = fraction @ ((u+v)**2/4+(u-v)**2/12)
        results.append(dict(bounds_m=[a,b,c,d], window_s=[start,end], corners=gains.tolist(),
                            motion_m=motion.tolist(), mean_m=float(mean),
                            temporal_std_m=float(np.sqrt(variance))))
    if frequencies_Hz is not None:
        from .exposure_sampling import audit
        for row in results:
            row["sampling"] = audit(t, row["window_s"], frequencies_Hz)
    return dict(frame=frame, times_s=t.tolist(), sensors=results)

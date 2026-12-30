"""A fixed laboratory square on a heated triangular prism, synthetic s film."""
import argparse
import json

import numpy as np

from os_physics import mesh, solve
from os_physics.overlap import _clip, _shape, TRIANGLE_RULE
from .feedback_roots import problem
from .feedback_stack import power
from .feedback_walk import L


def prism(n, depth, *, axis_fractions=None):
    # Freudenthal tetrahedra respect x=y. Reflect y to get x+y=L.
    g = mesh.solve([n, n, depth], [L]*3, "bench", axis_fractions=axis_fractions)
    x = np.asarray(g["nodes_m"])
    keep = x[:, 0] <= x[:, 1]
    x[:, 1] = L-x[:, 1]
    index = np.cumsum(keep)-1

    def cut(connectivity):
        ids = np.array(connectivity)
        ids = index[ids[keep[ids].all(axis=1)]]
        ids[:, [0, 1]] = ids[:, [1, 0]]
        return ids.tolist()

    cells = cut(g["tetrahedra"])
    if len(cells) != 3*n*n*depth:
        raise RuntimeError("mesh does not conform to prism edge")
    x = x[keep]
    rear = np.flatnonzero(x[:, 2] == L).tolist()
    body = dict(frame="bench", nodes_m=x.tolist(), tetrahedra=cells, material_ids=[0]*len(cells),
                materials=[dict(E_Pa=70e9, nu=.25, alpha_per_K=2e-5)],
                fixed=[3*i+j for i in rear for j in range(3)])
    return dict(kind="assembly", structure=body, triangles=cut(g["faces"]["z-"]),
                conductivity_W_mK=[100.], fixed_K={str(i): 300. for i in rear},
                reference_K=300., observe=np.flatnonzero(x[:, 2] == 0).tolist())


def rule(order):
    if isinstance(order, str) and order == "symmetric5":
        # Fully symmetric degree-five cubature. Normalize to triangle mean.
        points, shares = [[1/3]*3], [9/40]
        for sign in (-1, 1):
            u = (6+sign*np.sqrt(15))/21
            for j in range(3):
                point = [u]*3
                point[j] = 1-2*u
                points.append(point)
                shares.append((155+sign*np.sqrt(15))/1200)
        return np.array(points), np.array(shares)
    if order is None:
        return TRIANGLE_RULE, np.full(3, 1/3)
    if type(order) is not int or order < 2:
        raise ValueError("use at least two Gauss points per axis")
    grid, weights = np.polynomial.legendre.leggauss(order)
    x, y = np.meshgrid((grid+1)/2, (grid+1)/2)
    # Duffy map from the unit square. Weights sum to one on each triangle.
    b = np.stack([1-x, x*(1-y), x*y], axis=2)
    return b.reshape(-1, 3), (.5*x*np.outer(weights, weights)).ravel()


def illuminate(case, u, temperature, incident, center=(.5, .5), width=.16, order=None):
    """Clip each displaced P1 face in lab xy, map to material barycentrics."""
    center = np.asarray(center)
    if (center.shape != (2,) or not np.isfinite(center).all() or not 0 < width < np.inf
            or not 0 < incident < np.inf or not np.isfinite(u).all()):
        raise ValueError("invalid beam or displacement")
    square = center+width*np.array([[-.5, -.5], [.5, -.5], [.5, .5], [-.5, .5]])
    x = np.asarray(case["structure"]["nodes_m"])
    points, watts, angles, readings = [], [], [], []
    bound = 0.
    bary, shares = rule(order)
    for ids in case["triangles"]:
        ref = x[ids, :2]/L
        xyz = (x[ids]+u[ids])/L
        tri = xyz[:, :2]
        edges = tri[1:]-tri[0]
        gradient = np.linalg.solve(ref[1:]-ref[0], edges)-np.eye(2)
        bound = max(bound, np.linalg.norm(gradient, ord=2))
        if bound >= 1:
            raise RuntimeError("projected injectivity unresolved")
        normal = np.cross(xyz[2]-xyz[0], xyz[1]-xyz[0])
        angle = np.degrees(np.arctan2(np.linalg.norm(normal[:2]), normal[2]))
        for area, patch in _clip(square, tri):
            b = _shape(tri, np.linalg.inv(edges), bary @ patch)
            points.extend((b @ x[ids]).tolist())
            readings.extend(300.+b @ (temperature[ids]-300.))
            watts.extend(incident*area*shares/width**2)
            angles.extend([angle]*len(bary))
    hit = sum(watts)
    if hit > incident*(1+1e-12):
        raise RuntimeError("excess coverage")
    report = dict(intercepted_W=hit, missed_W=incident-hit, gradient_norm=bound, rays=len(points))
    return report, points, np.array(watts), np.array(angles), np.array(readings)


def absorb(watts, angles, temperatures):
    if np.any((temperatures < 300.) | (temperatures > 360.)):
        raise ValueError("outside synthetic film range")
    a = np.radians(angles)
    c = np.cos(a)
    q = np.sqrt((3.5+.005*(temperatures-300)+.002j)**2-np.sin(a)**2)
    s = np.sqrt(1.5**2-np.sin(a)**2)
    r, t = (c-q)/(c+q), (q-s)/(q+s)
    z = np.exp(2j*np.pi*q*5000/532)
    den = 1+r*t*z*z
    return watts*(1-abs((r+t*z*z)/den)**2-s/c*abs((1+r)*(1+t)*z/den)**2)


def study(n, depth, incident=.2, moving=True, center=(.5, .5), iterations=40,
          order=None, optical=None):
    if not 0 < incident < np.inf:
        raise ValueError("expected positive watts")
    if type(iterations) is not int or iterations < 1:
        raise ValueError("expected positive iteration count")
    case = prism(n, depth)
    x = np.array(case["structure"]["nodes_m"])
    temperature = np.full(len(x), 300.)
    u = np.zeros_like(x)
    trace = []
    row = dict(n=n, depth=depth, incident_W=incident, center=list(center), moving=moving,
               order=order, cells=len(case["structure"]["tetrahedra"]), trace=trace)
    try:
        for _ in range(iterations):
            frame = u if moving else np.zeros_like(u)
            info, points, weights, angles, values = illuminate(case, frame, temperature, incident, center, order=order)
            trace.append(info)
            if not points:
                raise ValueError("beam missed")
            q = absorb(weights, angles, values)
            load = dict(points_m=points, frame="bench", source="synthetic s film",
                        power_W=q.tolist(), total_W=float(q.sum()))
            state = solve(dict(case, absorption=load))
            new = np.array(state["temperature_K"])
            displacement = np.array(state["structure"]["displacement_m"])
            info.update(absorbed_W=float(q.sum()), balance_W=state["balance_W"],
                        change_K=float(max(abs(new-temperature))),
                        change_m=float(abs(displacement-u).max()))
            u, temperature = displacement, new
            if info["change_K"] < 1e-9 and info["change_m"] < 1e-14:
                _, beam, law = problem()
                ref = [power(dict(power_W=w, angle_deg=a, wavelength_nm=532, polarization="s"),
                             beam["stack"], v-300., law["dn_per_K"], law["dk_per_K"])[2]
                       for w, a, v in zip(weights, angles, values, strict=True)]
                if optical is not None:
                    from os_physics.feedback import iterate
                    beam["rays"] = [dict(point_m=p, angle_deg=float(a), power_W=float(w),
                                         band="green", wavelength_nm=532, polarization="s")
                                    for p, a, w in zip(points, angles, weights, strict=True)]
                    try:
                        check = iterate(case, beam, optical, initial_temperature_K=values,
                                        max_iterations=1, tolerance_K=1e-7, **law)
                        result = check["assembly"]
                        row.update(live_delta_K=float(abs(new-result["temperature_K"]).max()),
                                   live_delta_m=float(abs(u-result["structure"]["displacement_m"]).max()),
                                   live_delta_W=float(abs(q-check["absorption"]["power_W"]).sum()))
                    except (RuntimeError, ValueError) as exc:
                        row["live_unresolved"] = str(exc)
                return dict(row, matrix_error_W=float(sum(abs(q-ref))), peak_K=float(new.max()),
                            temperature_K=new.tolist(), displacement_m=u.tolist(),
                            min_z_m=float(u[:, 2].min()), max_z_m=float(u[:, 2].max()))
    except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
        return dict(row, unresolved=str(exc))
    return dict(row, unresolved="iteration budget")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", nargs="+", type=int, default=[2, 4])
    p.add_argument("--depth", nargs="+", type=int, default=[1, 2])
    p.add_argument("--incident", type=float, default=.2)
    p.add_argument("--order", type=int)
    p.add_argument("--live", action="store_true")
    args = p.parse_args()
    optical = None
    if args.live:
        from os_photonics import solve as optical
    for n in args.n:
        for depth in args.depth:
            for moving in (False, True):
                row = study(n, depth, args.incident, moving, order=args.order, optical=optical)
                print(json.dumps(row, allow_nan=False), flush=True)

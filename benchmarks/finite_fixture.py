"""Finite bilateral pads and a closing stop on a warm instrument plate."""
import argparse
import json

import numpy as np

from os_physics import solve
if __package__:
    from .fixture_sign import case as plate
else:
    from fixture_sign import case as plate


def _patch(nodes, faces, bounds):
    x0,y0,x1,y1 = bounds
    tol = 1e-10
    select = []
    for face in faces:
        points = nodes[face,:2]*1000.
        if (np.all(points >= [x0-tol,y0-tol]) and np.all(points <= [x1+tol,y1+tol])):
            select.append(face)
    if not select:
        raise ValueError("window contains no complete triangles")
    triangles = nodes[select]
    areas = np.linalg.norm(np.cross(triangles[:,1]-triangles[:,0], triangles[:,2]-triangles[:,0]),axis=1)/2
    coverage = float(areas.sum())
    if abs(coverage-(x1-x0)*(y1-y0)*1e-6)>1e-16:
        raise ValueError("mesh must cover the full requested window")
    center = np.average(triangles.mean(axis=1), axis=0, weights=areas)
    return select,dict(bounds_mm=bounds, area_m2=coverage, centroid_m=center.tolist(), count=len(select))


def case(edge_mm=14, stiffness=1e12, gap_nm=None, plane=1, layers=1, top_K=300.1, bottom_K=300., order=2):
    model = plate(edge_mm,top_K,bottom_K,order,plane,layers)
    structure = model["structure"]
    # Horizontal datums remove only x,y rigid translation and in-plane rotation.
    structure["fixed"] = [d for d in structure["fixed"] if d%3 != 2]
    nodes = np.asarray(structure["nodes_m"])
    grid = solve(dict(kind="mesh", frame="bench", size_m=[.02,.008,.004], shape=[10*plane,2*plane,layers]))
    if not np.array_equal(nodes,grid["nodes_m"]):
        raise ValueError("inconsistent fixture grid")
    windows = [[0,0,2,4],[edge_mm-2,0,edge_mm,4],[0,4,2,8]]
    if gap_nm is not None:
        windows.append([18,0,20,8])
    stops, patches = [], []
    for i, bounds in enumerate(windows):
        faces, patch = _patch(nodes,grid["faces"]["z-"],bounds)
        group = dict(faces=faces,normal=[0,0,-1],stiffness_N_m3=stiffness)
        if i==3:
            group.update(gap_m=gap_nm*1e-9,subdivisions=1)
        stops.append(group)
        patches.append(patch)
    structure["stops"] = stops
    info = model["metadata"]
    del info["pin_mm"]
    info["horizontal_datums"] = info.pop("pins")[:2]
    info.update(source="Synthetic finite normal restraints",patches=patches,gap_nm=gap_nm)
    return model


def weak_limit(info):
    # Exact rectangular integration of the free quadratic plus rigid-plane
    # displacement. In the weak-pad limit net force and both moments vanish.
    nodes,weights = np.polynomial.legendre.leggauss(3)
    matrix, rhs = np.zeros((3,3)),np.zeros(3)
    g = (info["top_K"]-info["bottom_K"])/.004
    for patch in info["patches"][:3]:
        x0,y0,x1,y1 = np.array(patch["bounds_mm"])*.001
        for s,w in zip(nodes,weights):
            for t,v in zip(nodes,weights):
                x,y = (x1+x0+s*(x1-x0))/2,(y1+y0+t*(y1-y0))/2
                h = np.array([1,x,y])
                area = w*v*(x1-x0)*(y1-y0)/4
                matrix += area*np.outer(h,h)
                rhs += area*h*1e-5*g*(x*x+y*y)
    return float(2e-5*g*.008-np.linalg.solve(matrix,rhs)[1])


def evaluate(**settings):
    model = case(**settings)
    info = model["metadata"]
    data = solve(model)
    s = data["structure"]
    i,j = info["probes"]
    u = s["displacement_m"]
    groups = s["stop_resultants"]
    forces = [r["force_N"][2] for r in groups]
    moment = np.sum([r["moment_Nm"] for r in groups],axis=0)
    return dict(settings=settings, tilt_rad=(u[i][2]-u[j][2])/.008,
                weak_open_rad=weak_limit(info), force_N=forces, net_N=sum(forces),
                net_moment_Nm=moment.tolist(), areas_m2=[r["area_m2"] for r in groups])


def scan(error_K, intervals=6, **settings):
    """Sweep differential temperature errors with fixed mean, including interior switches."""
    if not np.isfinite(error_K) or error_K < 0 or type(intervals) is not int or intervals < 1:
        raise ValueError("use a nonnegative temperature error and positive interval count")
    top, bottom = settings.get("top_K",300.1),settings.get("bottom_K",300.)
    rows = []
    for shift in np.linspace(-error_K,error_K,intervals+1):
        row = evaluate(**dict(settings,top_K=top+float(shift),bottom_K=bottom-float(shift)))
        rows.append(dict(shift_K=float(shift),tilt_rad=row["tilt_rad"],
                         stop_N=row["force_N"][3] if len(row["force_N"])==4 else None))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edge-mm", type=int, choices=[14,16,18],default=14)
    parser.add_argument("--stiffness", type=float, default=1e12)
    parser.add_argument("--gap-nm", type=float)
    parser.add_argument("--plane", type=int, default=1)
    parser.add_argument("--layers", type=int, default=1)
    parser.add_argument("--order", type=int, default=2)
    parser.add_argument("--top-K", type=float, default=300.1)
    parser.add_argument("--bottom-K", type=float, default=300.)
    parser.add_argument("--emit",action="store_true")
    parser.add_argument("--scan-K",type=float)
    args = vars(parser.parse_args())
    emit, error = args.pop("emit"), args.pop("scan_K")
    if emit and error is not None:
        parser.error("emit selects one assembly, omit scan-K")
    result = scan(error,**args) if error is not None else case(**args) if emit else evaluate(**args)
    print(json.dumps(result,allow_nan=False))

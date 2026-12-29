"""Two optical quadratures crossed with two thermoelastic grids, SI bench frame."""
import argparse
import json
import math

import numpy as np

from os_physics import solve


def optics(subdivisions):
    from os_photonics import solve as optical
    # Explicit synthetic pupil so that future example defaults cannot change the study.
    request = dict(task="pupilheat", source="synthetic", origin_m=[2e-7,2e-7,0],
                   axes_bench=np.eye(3).tolist(), subdivisions=subdivisions,
                   device=dict(wavelength_nm=500, dx_nm=400, dy_nm=400, substrate_n=1.5,
                               layers=[dict(n=[2,.3], thickness_nm=80)], ex=[[[0,0]]*4],
                               ey=[[[a*1e6,0] for a in (2.6,2.8,1.4,1.2)]]))
    field = optical(request)["result"]
    if abs(field["balance_error_W"]) > 1e-15:
        raise ValueError("optical balance failed")
    return field


def plate(n, heat, mirror_axes=""):
    shape = [4*n,2*n,n]
    mesh = solve(dict(kind="mesh", shape=shape, mirror_axes=mirror_axes, size_m=[1.6e-6,4e-7,2e-7], frame="bench"))
    # Identical 5 x 3 entrance-face locations on both grids, x fastest.
    observe = [i*n + j*n*(4*n+1) for j in range(3) for i in range(5)]
    fixed = mesh["node_sets"]["x-"]
    nodes = mesh["nodes_m"]
    cells = mesh["tetrahedra"]
    structure = dict(nodes_m=nodes, tetrahedra=cells, material_ids=[0]*len(cells),
                     materials=[dict(E_Pa=130e9, nu=.27, alpha_per_K=2.6e-6)],
                     frame="bench", fixed=[3*i+j for i in fixed for j in range(3)])
    return dict(kind="assembly", structure=structure, observe=observe, absorption=heat,
                reference_K=300, conductivity_W_mK=[150], triangles=mesh["faces"]["z-"],
                tolerance_m=1e-12, fixed_K={str(i):300 for i in fixed})


def evaluate(case):
    result = solve(case)
    p = result["projection"]
    if p["uncovered_indices"] or abs(p["balance_error_W"]) > 1e-15 or abs(result["balance_W"]) > 1e-12:
        raise ValueError("check heat transfer and thermal ledger")
    normal = np.array(result["pose"]["rotation"])[:,2]
    return dict(points=len(p["covered_indices"]), coverage=p["point_coverage"],
                max_distance_m=p["max_distance_m"], centroid_shift_m=p["covered_centroid_shift_m"],
                mapped_W=p["mapped_W"], unmapped_W=p["unmapped_W"], mapping_error_W=p["balance_error_W"],
                thermal_error_W=result["balance_W"], max_nodal_W=max(p["nodal_power_W"]),
                peak_K=max(result["temperature_K"]), tilt_y_rad=math.atan2(normal[0], normal[2]))


def differences(rows, name):
    a, b, c, d = (rows[k][name] for k in ("s1_n1","s8_n1","s1_n2","s8_n2"))
    return dict(optics_at_n1=b-a, optics_at_n2=d-c, mesh_at_s1=c-a, mesh_at_s8=d-b,
                interaction=(d-c)-(b-a), diagonal=d-a)


def study():
    fields = {s: optics(s) for s in (1,8)}
    first, last = fields.values()
    if (abs(first["heat"]["total_W"] - last["heat"]["total_W"]) > 1e-15
            or math.dist(first["centroid_m"], last["centroid_m"]) > 1e-16):
        raise ValueError("optical power or centroid changed")
    rows, controls = {}, {}
    for n in (1,2):
        for s, field in fields.items():
            rows[f"s{s}_n{n}"] = evaluate(plate(n, field["heat"]))
        dark = dict(frame="bench", source="zero absorption control", points_m=[[8e-7,2e-7,0]],
                    power_W=[0], total_W=0)
        control = controls[f"n{n}"] = evaluate(plate(n, dark))
        if abs(control["peak_K"]-300) > 1e-9 or abs(control["tilt_y_rad"]) > 1e-12:
            raise ValueError("dark control failed")
    return dict(optical={s:dict(total_W=f["heat"]["total_W"], centroid_m=f["centroid_m"],
                                balance_error_W=f["balance_error_W"]) for s,f in fields.items()},
                cases=rows, dark=controls, changes={k:differences(rows,k) for k in ("peak_K","tilt_y_rad")})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", nargs=2, type=int, metavar=("SUBDIVISIONS","N"))
    args = parser.parse_args()
    if args.emit:
        s,n = args.emit
        if s not in (1,8) or n not in (1,2):
            parser.error("select subdivisions 1 or 8 and n 1 or 2")
        output = plate(n, optics(s)["heat"])
    else:
        output = study()
    print(json.dumps(output, allow_nan=False))

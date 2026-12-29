"""Probe signed plate tilt under fixture location and thermometer errors."""
import argparse
import json
from decimal import Decimal
from math import isfinite

from os_physics import solve


def case(pin_mm=14, top_K=300.1, bottom_K=300., order=2, plane=1, layers=1, gap_nm=None):
    if pin_mm not in (14,16,18):
        raise ValueError("use the registered 14, 16 or 18 mm pin")
    table = dict(kind="material_table", source="Synthetic exact affine coupon", nu=.25, reference_K=300.,
                 csv_text="T_K,E_Pa,length_ratio\n299,7e10,.99998\n300,7e10,1\n301,7e10,1.00002")
    material = solve(table)["mechanics"]["assembly_material"]
    grid = solve(dict(kind="mesh", frame="bench", size_m=[.02,.008,.004],
                      shape=[10*plane, 2*plane, layers]))
    nodes = grid["nodes_m"]
    def point(x,y,z):
        return next(i for i,xyz in enumerate(nodes) if all(abs(1000*a-b)<1e-10 for a,b in zip(xyz,(x,y,z))))
    pins = [point(0,0,0),point(pin_mm,0,0),point(0,8,0)]
    fixed = [3*i+d for j,i in enumerate(pins) for d in range(j,3)]
    structure = {k:grid[k] for k in ("frame","nodes_m","tetrahedra")}
    structure.update(materials=[material],material_ids=[0]*len(grid["tetrahedra"]),fixed=fixed,order=order)
    if gap_nm is not None:
        strip = [face for face in grid["faces"]["z-"] if min(nodes[i][0] for i in face) >= .018-1e-12]
        structure["stops"] = [dict(faces=strip, normal=[0,0,-1], gap_m=gap_nm*1e-9,
                                   stiffness_N_m3=1e12, subdivisions=1)]
    temperatures = {str(i):value for side,value in [("z-",bottom_K),("z+",top_K)]
                    for i in grid["node_sets"][side]}
    probes = [point(x,4,4) for x in (4,12)]
    return dict(kind="assembly", structure=structure, reference_K=300., observe=grid["node_sets"]["z+"],
                conductivity_W_mK=[100.], fixed_K=temperatures, absorption=None, triangles=[],
                metadata=dict(source="Synthetic three-point plate fixture", table=table, pin_mm=pin_mm,
                              pins=pins, probes=probes, top_K=top_K, bottom_K=bottom_K, gap_nm=gap_nm))


def free_range(pin_mm, top_K, bottom_K, pin_error_mm, error_K):
    """Extrema of the no-stop continuum solution under bounded independent errors."""
    if (not all(isfinite(x) for x in (pin_mm, top_K, bottom_K, pin_error_mm, error_K))
            or min(pin_error_mm,error_K)<0 or pin_mm-pin_error_mm<=0 or pin_mm+pin_error_mm>20
            or min(top_K,bottom_K)-error_K<299 or max(top_K,bottom_K)+error_K>301):
        raise ValueError("keep pin inside plate, errors nonnegative and temperatures inside table")
    # Decimal input avoids assigning a sign to a touching endpoint such as 300.1 - 300 - 0.1.
    pin, hi, lo, dp, dt = map(lambda v: Decimal(str(v)), (pin_mm,top_K,bottom_K,pin_error_mm,error_K))
    values = [float(Decimal("0.0000025")*(16-pin+p*dp)*(hi-lo+t*2*dt))
              for p in (-1,1) for t in (-1,1)]
    return dict(range_rad=[min(values),max(values)],
                sign="positive" if min(values)>0 else "negative" if max(values)<0 else "unresolved")


def evaluate(**settings):
    model = case(**settings)
    info = model["metadata"]
    result = solve(model)
    u = result["structure"]["displacement_m"]
    i,j = info["probes"]
    tilt = (u[i][2]-u[j][2])/.008
    gradient = (info["top_K"]-info["bottom_K"])/.004
    exact = 2e-5*gradient*(16-info["pin_mm"])*.001/2
    error = max(abs(t-(info["bottom_K"]+gradient*xyz[2]))
                for xyz,t in zip(model["structure"]["nodes_m"],result["temperature_K"]))
    stop = result["structure"].get("stop_resultants")
    return dict(settings=settings, tilt_rad=tilt, free_reference_rad=exact, temperature_error_K=error,
                stop_N=stop[0]["force_N"][2] if stop else None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    parser.add_argument("--pin-mm", type=int, default=14)
    parser.add_argument("--top-K", type=float, default=300.1)
    parser.add_argument("--bottom-K", type=float, default=300.)
    parser.add_argument("--gap-nm", type=float)
    parser.add_argument("--plane", type=int, default=1)
    parser.add_argument("--layers", type=int, default=1)
    parser.add_argument("--order", type=int, default=2)
    parser.add_argument("--error-K", type=float, default=0.)
    parser.add_argument("--pin-error-mm", type=float, default=0.)
    args = vars(parser.parse_args())
    emit = args.pop("emit")
    dt,dp = args.pop("error_K"),args.pop("pin_error_mm")
    if (dt or dp) and (emit or args["gap_nm"] is not None):
        parser.error("error bounds apply only to the analytic free solution without --emit or --gap-nm")
    if emit:
        result = case(**args)
    else:
        result = evaluate(**args)
        if args["gap_nm"] is None:
            result["free_bounds"] = free_range(args["pin_mm"],args["top_K"],args["bottom_K"],dp,dt)
    print(json.dumps(result,allow_nan=False))

"""Compare area-matched steady thermal laws for the finite plate fixture."""
import argparse
import json
import math

import numpy as np

from os_physics.project import run

if __package__:
    from .finite_fixture import case as fixture
else:
    from finite_fixture import case as fixture


def case(local=True, gap_nm=17.23, slope=25000., bath_K=299., depth=1, layers=1, plane=1,
         reflect=None, rest_nm=None, modulus_GPa=None, modulus_slope_per_K=None):
    plate = fixture(gap_nm=gap_nm,layers=layers,plane=plane)
    info = plate["metadata"]
    body = plate["structure"]
    coords = body["nodes_m"]
    def point(index, axes):
        return dict(part="plate",point_m=coords[index],fixed_axes=axes)
    a,b = info["horizontal_datums"]
    i,j = info["probes"]
    anchors = dict(a=point(a,[0,1]), b=point(b,[1]), left=point(i,[]), right=point(j,[]),
                   top=dict(part="plate",face="z+"),
                   sink=dict(part="plate",face="z-",window_m=[[0,0,0],[.018,.008,0]]))
    for name,patch,stop in zip(("pad1","pad2","pad3","shoe"),info["patches"],body["stops"]):
        x,y,X,Y = patch["bounds_mm"]
        law = {k:v for k,v in stop.items() if k!="faces"}
        if name=="shoe":
            law.update(subdivisions=depth)
        anchors[name] = dict(part="plate",face="z-",window_m=[[x*.001,y*.001,0],[X*.001,Y*.001,0]],stop=law)
    model = dict(kind="parts",frame="bench",source="Synthetic finite fixture, matched background",
                 parts=dict(plate=dict(shape=[10*plane,2*plane,layers],size_m=[.02,.008,.004],origin_m=[0,0,0],material="metal")),
                 materials=dict(metal=body["materials"][0]),bonds=[],anchors=anchors,tolerance_m=1e-10,order=2,
                 thermal=dict(conductivity_W_mK=dict(metal=100.),reference_K=300.,observe="top",
                              absorption=None,fixed_K=dict(top=300.1),
                              thermal_baths=dict(sink=dict(h_W_m2K=2500.,bath_K=bath_K))))
    if modulus_GPa is not None:
        if not 0 < modulus_GPa < np.inf:
            raise ValueError("positive finite modulus required")
        model["materials"]["metal"]["E_Pa"] = float(modulus_GPa)*1e9
        model["source"] += ", synthetic modulus override at 300 K"
    if modulus_slope_per_K is not None:
        if not -1 < modulus_slope_per_K < 1:
            raise ValueError("modulus must stay positive over 299 to 301 K")
        model["materials"]["metal"]["stiffness_law"] = dict(
            slope_per_K=float(modulus_slope_per_K), range_delta_K=[-1., 1.])
        model["source"] += ", synthetic linear modulus relative to 300 K"
    if reflect is not None:
        # Mirror the isotropic physical problem on the same tetrahedral grid.
        # Anchor names keep their original physical meaning in the readout.
        if reflect not in ("x", "y"):
            raise ValueError("reflect must be x or y")
        axis = ("x", "y").index(reflect)
        length = model["parts"]["plate"]["size_m"][axis]
        for anchor in anchors.values():
            if "point_m" in anchor:
                xyz = anchor["point_m"]
                xyz[axis] = length-xyz[axis]
            if "window_m" in anchor:
                lo, hi = anchor["window_m"]
                lo[axis], hi[axis] = length-hi[axis], length-lo[axis]
        model["source"] += f", reflected {reflect} coordinates with original probe names"
    if rest_nm is not None:
        if np.shape(rest_nm) != (3,) or not np.isfinite(rest_nm).all():
            raise ValueError("supply three signed finite offsets in nm")
        for i, value in enumerate(rest_nm, 1):
            anchors[f"pad{i}"]["stop"]["rest_m"] = float(value)*1e-9
    area = info["patches"][-1]["area_m2"]
    request = dict(model=model,anchor="shoe",source="Synthetic matched slopes over full stop area",
                   bath_K=bath_K,background_W_m2K=2500.)
    if local:
        request.update(slope_W_m2K_Pa=slope*area,relaxation=1.,tolerance_Pa=.001)
    else:
        request.update(slope_W_m2K_N=slope,bracket_N=[0,.3],tolerance_N=1e-9)
    return request


def summarize(local=True, *, initial_Pa=None, **kwargs):
    request = case(local,**kwargs)
    if initial_Pa is not None:
        if not local:
            raise ValueError("pressure start requires a local law")
        request["initial_Pa"] = initial_Pa
    data = run(request,"stop_patch" if local else "stop_bath")
    anchors = data["result"]["anchors"]
    shoe = anchors["shoe"]
    area = shoe["area_m2"]
    r = shoe["stop_resultant"]
    force = -r["normal_force_N"]
    conductance = (data["conductance_W_K"] if local else data["h_W_m2K"]*area)
    matched = (request["background_W_m2K"]+kwargs.get("slope",25000.)*force)*area
    def height(key):
        return anchors[key]["mean_displacement_m"][2]
    t = data["result"]["fields"]["temperature_K"]
    return dict(temperature_range_K=[min(t), max(t)], tilt_rad=(height("left")-height("right"))/.008, compression_N=force,
                coverage=r["active_area_m2"]/area, coverage_range=(np.asarray(r["active_area_range_m2"])/area).tolist(),
                shoe_W=data["heat_W"], total_W=data["heat_W"]+data["result"]["fields"]["thermal_baths"][0]["heat_W"],
                conductance_W_K=conductance, mismatch_W_K=conductance-matched,
                uniform_at_same_field_W=conductance*(shoe["mean_temperature_K"]-request["bath_K"]))


def sample_sign(angles):
    """Classify only the observed range, including a zero at either end."""
    low, high = min(angles), max(angles)
    return dict(range_rad=[low, high],
                sign="positive" if low > 0 else "negative" if high < 0 else "unresolved")


def scan(error_K, bath_K=299., **settings):
    """Repeat paired solves with a common offset on both cooling regions."""
    temperatures = [bath_K-error_K, bath_K, bath_K+error_K]
    if not 0 < temperatures[0] < bath_K < temperatures[-1] < math.inf:
        raise ValueError("need three distinct positive finite bath temperatures")
    samples = []
    for temperature in temperatures:
        uniform = summarize(False, bath_K=temperature, **settings)
        local = summarize(True, bath_K=temperature, **settings)
        samples.append(dict(bath_K=temperature, uniform=uniform, local=local,
                            delta_rad=local["tilt_rad"]-uniform["tilt_rad"]))
    summary = {}
    for name in ("uniform", "local"):
        values = [row[name]["tilt_rad"] for row in samples]
        crossings = []
        for a,b,x,y in zip(temperatures, temperatures[1:], values, values[1:]):
            if x < 0 < y or y < 0 < x:
                crossings.append(dict(interval_K=[a,b], linear_zero_K=a-x*(b-a)/(y-x)))
        summary[name] = dict(**sample_sign(values), sign_changes=crossings,
                             zero_samples_K=[k for k,v in zip(temperatures,values) if v == 0])
    summary["local_minus_uniform"] = sample_sign([row["delta_rad"] for row in samples])
    return dict(settings=settings, samples=samples, sampled=summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reflect", choices=("x", "y"))
    parser.add_argument("--uniform", action="store_true")
    parser.add_argument("--gap-nm", type=float, default=17.23)
    parser.add_argument("--rest-nm", type=float, nargs=3, help="pad 1, 2 and 3 offsets along -z")
    parser.add_argument("--bath-K", type=float, default=299.)
    parser.add_argument("--modulus-GPa", type=float, help="synthetic modulus at 300 K")
    parser.add_argument("--modulus-slope-per-K", type=float, help="fractional slope over 299 to 301 K")
    parser.add_argument("--slope", type=float, default=25000.)
    parser.add_argument("--depth", type=int, default=1)
    parser.add_argument("--layers", type=int, default=1)
    parser.add_argument("--plane", type=int, default=1)
    parser.add_argument("--emit", action="store_true")
    parser.add_argument("--scan-K", type=float, help="paired bath scan at nominal and ± this offset")
    args = vars(parser.parse_args())
    error = args.pop("scan_K")
    emit = args.pop("emit")
    uniform = args.pop("uniform")
    if error is not None:
        if emit or uniform:
            parser.error("--scan-K solves both laws without --emit or --uniform")
        result = scan(error, **args)
    else:
        result = (case if emit else summarize)(local=not uniform, **args)
    print(json.dumps(result, allow_nan=False))

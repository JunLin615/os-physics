"""Energy and finite-speed control of a mixed axial aperture on pulse seven."""
import argparse
import json
from math import hypot, sqrt

import numpy as np

from os_physics.project import run
from .base_probe_arrival import TAU
from .base_probe_arrival_mixed import YS, ZS, inputs

GATES_US = ((4713.9, 4714.1), (4713., 4715.), (4715., 4735.))


def envelope(radius_m, gates_s):
    """Square half-width, uniform area mean, axial component of a four-point contrast."""
    gates = np.asarray(gates_s, float)
    if not 0 < radius_m < .001:
        raise ValueError("positive square half-width below 1 mm required")
    if gates.ndim != 2 or gates.shape[1] != 2 or not len(gates) or not np.all(
            (gates[:, 0] >= 0) & (gates[:, 1] > gates[:, 0]) & (gates[:, 1] <= .005)):
        raise ValueError("positive gates inside the drive history required")
    first = hypot(.2, .027-radius_m, .044-radius_m)/sqrt(1920)
    age = np.maximum(gates-first, 0.)
    # L2 norm of the signed averaging density is 2 / sqrt(area).
    # The latest gate ends by 5 ms, less than 400 us after the first mixed arrival.
    scale = sqrt(.002)*hypot(3250, 2000)*sqrt(2/40)/radius_m
    if not np.isfinite(scale):
        raise ValueError("aperture too small to represent the bound")
    # Positive divided difference of age^(9/2) via square roots.
    a, b = np.sqrt(age.T)
    divided = sum(a**i*b**(8-i) for i in range(9))/np.where(b > 0, a+b, 1.)
    return first, scale*divided*(np.diff(age)/np.diff(gates)).ravel()/(2.5*3.5*4.5*TAU)


def tent_envelope(radius_m, gates_s, *, separate=False):
    """Tangential y trace with a normalized tent in y and constant density in z."""
    first, axial = envelope(radius_m, gates_s)
    h = np.maximum(np.asarray(gates_s)[:, 1]-first, 0.)
    return first, axial*tent_ratio(sqrt(3)*h/(2*radius_m), separate)


def tent_ratio(gradient, separate=False):
    """Tent-to-uniform weight norm and tangential-to-axial trace factor."""
    shear = 2/sqrt(640)
    factor = shear+gradient
    if not separate:
        # Share the kinetic norm across velocity components. Maximise
        # sqrt(1-s²) (shear + gradient*s) over 0 <= s <= 1.
        s = 2*gradient/(shear+np.hypot(shear, np.sqrt(8)*gradient))
        factor = np.sqrt(1-s*s)*(shear+gradient*s)
    return (2/sqrt(3))*np.sqrt(factor/(2/40))


def patch_request(n, transverse, gates_s, axis):
    data = inputs(n, transverse)
    names = [f"{axis}_{y}_{z}" for y in (YS[0], YS[2]) for z in ZS]
    data["relative_probes"] = {
        name: dict(data["relative_probes"][name], windows_s=gates_s.tolist())
        for name in names}
    return data


def area_request(n=12, transverse=2, radius_um=10., tangent=False):
    """Actual square means, also where a patch crosses mesh edges."""
    r = radius_um*1.e-6
    gates = np.array(GATES_US)*1.e-6
    envelope(r, gates)
    data = patch_request(n, transverse, gates, "y" if tangent else "x")
    for row in data["relative_probes"].values():
        x, y, z = row.pop("point_m")
        row["patch_m"] = [[x, y-r, z-r], [x, y+r, z-r], [x, y-r, z+r]]
        if tangent:
            row["response_uv"] = dict(u=[0., .5, 1.], v=[0., 1.], values=[[0, 0], [1, 1], [0, 0]])
    data["source"] = "Seventh synthetic pulse, post hoc square contrast"
    return data


def clearance(nodes, candidate):
    """Largest axis-aligned square half-width about the projected point on this triangle."""
    triangle = np.array(nodes)[candidate["vertices"]]
    if not np.allclose(triangle[:, 0], .2, rtol=0., atol=1e-14):
        raise ValueError("tip triangle required")
    slopes = np.linalg.inv(np.column_stack((triangle[:, 1:], np.ones(3))))[:2]
    return min(candidate["weights"]/np.sum(abs(slopes), axis=0))


def study(n=12, transverse=2, radius_um=10., tangent=False):
    gates = np.array(GATES_US)*1e-6
    axis = "y" if tangent else "x"
    first, bound = (tent_envelope if tangent else envelope)(radius_um*1e-6, gates)
    data = patch_request(n, transverse, gates, axis)
    result = run(data, "base_history")
    total = np.zeros(len(gates))
    margin = np.inf
    for y, sy in zip((YS[0], YS[2]), (1, -1), strict=True):
        for z, sz in zip(ZS, (1, -1), strict=True):
            probe, = result["relative_probes"][f"{axis}_{y}_{z}"]["candidates"]
            if probe["truncation"]["omitted_count"]:
                raise ArithmeticError("full coordinates required")
            margin = min(margin, clearance(data["structure"]["nodes_m"], probe))
            total += sy*sz*np.array(probe["predicted_m"])
    if margin < radius_um*1e-6:
        raise ValueError("aperture crosses an element edge")
    return dict(axis=axis, tent_y=tangent, cells=[n, transverse, transverse], half_width_um=radius_um,
                available_half_width_m=float(margin), gates_us=GATES_US,
                earliest_s=first, continuum_abs_upper_m=bound.tolist(),
                tetra_m=total.tolist(), error_floor_m=np.maximum(abs(total)-bound, 0.).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=12)
    parser.add_argument("--transverse", type=int, default=2)
    parser.add_argument("--radius-um", type=float, default=10.)
    parser.add_argument("--tangent", action="store_true")
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    output = (area_request(args.n, args.transverse, args.radius_um, args.tangent) if args.emit
              else study(args.n, args.transverse, args.radius_um, args.tangent))
    print(json.dumps(output, allow_nan=False))

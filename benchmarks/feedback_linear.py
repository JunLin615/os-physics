"""Fix linear polarization in the laboratory while the coated gauge deforms."""
import argparse
import json

import numpy as np

from os_physics.feedback import iterate
from .feedback_stack import setup
from .feedback_walk import intersect, nodes


def fraction(angle, azimuth, inward):
    """Lab E = cos(azimuth)*s0 + sin(azimuth)*p0. Return local s power share."""
    a, phi = np.radians([angle, azimuth])
    direction = np.array([np.sin(a), 0., np.cos(a)])
    s = np.cross(inward, direction)
    if np.linalg.norm(s) == 0:
        # The two isotropic power coefficients coincide at normal incidence.
        return float(np.cos(phi)**2)
    s /= np.linalg.norm(s)
    E = np.array([np.sin(phi)*np.cos(a), np.cos(phi), -np.sin(phi)*np.sin(a)])
    return float(np.clip((s @ E)**2, 0., 1.))


def split(rays, shares):
    out = []
    for ray, f in zip(rays, shares, strict=True):
        if not 0 <= f <= 1:
            raise ValueError("invalid s power share")
        for pol, weight in (("s", f), ("p", 1-f)):
            if weight:
                out.append(dict(ray, polarization=pol, power_W=weight*ray["power_W"]))
    return out


def compare(angle, azimuth, optical, *, rotate=True, steps=8):
    case, beam, law = setup(angle, 2)
    case["structure"]["midpoint_axes"] = []
    targets = [[.0001, .00015, 0.], [.0007, .0002, 0.]]
    rays = [dict(r, point_m=t) for r, t in zip(beam["rays"], targets)]
    fractions = [fraction(angle, azimuth, [0., 0., 1.])]*2
    trace = []
    for _ in range(steps):
        beam["rays"] = split(rays, fractions)
        result = iterate(case, beam, optical, tolerance_K=1.e-9, **law)
        state = result["assembly"]
        hits = [intersect(nodes(state["structure"]), t, angle) for t in targets]
        updated = ([fraction(angle, azimuth, h["inward"]) for h in hits]
                   if rotate else fractions)
        change = max(abs(np.subtract(fractions, updated)))
        shift = max(np.linalg.norm(np.subtract(r["point_m"], h["point_m"]))
                    for r, h in zip(rays, hits))
        tilt = max(abs(r["angle_deg"]-h["angle_deg"]) for r, h in zip(rays, hits))
        trace.append(dict(s_fraction=fractions, nodal_K=state["temperature_K"],
                          thermal=result["trace"][-1], fraction_change=float(change),
                          change_deg=tilt, change_m=float(shift)))
        if change < 1.e-10 and shift < 1.e-14 and tilt < 1.e-9:
            return dict(trace=trace)
        fractions = updated
        for r, h in zip(rays, hits):
            r.update(point_m=h["point_m"], angle_deg=h["angle_deg"])
    return dict(trace=trace, unresolved="polarization feedback budget")


if __name__ == "__main__":
    from os_photonics import solve
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--angles", nargs="+", type=float, default=[0., 45., 70.])
    parser.add_argument("--azimuth", type=float, default=45.)
    args = parser.parse_args()
    for angle in args.angles:
        for rotate in (False, True):
            try:
                row = compare(angle, args.azimuth, solve, rotate=rotate)
            except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
                row = dict(unresolved=str(exc))
            print(json.dumps(dict(angle=angle, azimuth=args.azimuth, rotate=rotate, **row),
                             allow_nan=False), flush=True)

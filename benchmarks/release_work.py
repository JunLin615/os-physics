"""Use local sliding work, including released spring energy, to heat sliding slabs."""
import json
import math

import numpy as np

from .release_rejoin import history


def pulse(cap_Pa, stiffness_Pa_m, travel_m):
    """Cosine coefficients of loss, J/m². B moves negatively by travel_m."""
    if not (0 < cap_Pa < math.inf and 0 < stiffness_Pa_m < math.inf
            and 0 <= travel_m < math.inf):
        raise ValueError("positive cap scale and stiffness, nonnegative travel required")
    # C(x)=cap*(1+cos qx), initial shear C, cap falls linearly to zero.
    # Slip distance is travel+C/k. The weighted mean traction is C/2.
    spring = .5*cap_Pa**2/stiffness_Pa_m
    drive = .5*cap_Pa*travel_m
    return dict(stored_J_m2=1.5*spring, external_J_m2=drive,
                loss_J_m2=[1.5*spring+drive, 2*spring+drive, .5*spring])


def compare(travel_m, gap_travel_m, divisions, conversion):
    if not 0 <= conversion <= 1:
        raise ValueError("conversion must lie in [0,1]")
    a = (9., 1e6, .0001, 3e-5, "insulated")
    b = (1., 1e6, .0001, 1e-5, "insulated")
    dt = .001
    result = pulse(5e5, 1e12, travel_m)
    fields = []
    for mode, loss in enumerate(result["loss_J_m2"]):
        steps = [(dt, 0., -travel_m/dt, 0., (2*loss*conversion/dt, 0.)),
                 (dt, 0., gap_travel_m/dt, 0., None),
                 (dt, 0., 0., 0., (0., 0.))]
        fields.append(history(a, b, mode*math.tau/.001, divisions, steps))
    mean = result["loss_J_m2"][0]
    storage = fields[0][-1]["integral_J_m2"].real
    return dict(**result, travel_m=travel_m, gap_travel_m=gap_travel_m, divisions=divisions,
                conversion=conversion, storage_J_m2=storage.tolist(),
                residual_J_m2=float(mean*conversion-storage.sum()),
                unconverted_J_m2=mean*(1-conversion),
                origin_K=sum(f[-1]["surface_K"].real for f in fields).tolist(),
                second_harmonic_K=fields[2][-1]["surface_K"].real.tolist())


if __name__ == "__main__":
    for n in (8, 16, 32, 64):
        for gap in (0., .0005):
            print(json.dumps(compare(.5e-6, gap, n, .8), allow_nan=False))

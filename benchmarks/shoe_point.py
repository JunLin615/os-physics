"""Watch a fixed material point during cooling and reheating across P1 grids."""
import json
from itertools import product

import numpy as np

from .shoe_restart import coupon, reference


def compare(shape, point=(.02, .0049, .0037)):
    model, _ = coupon(*shape, gap_m=5.04e-6)
    ref = reference(model["structure"], gap_m=5.04e-6, condensed=True, point_m=point,
                    baths=[(.5, 290.), (1., 320.)], sample_s=[0., .5, 1.])
    ids = [ref["nodes"].index(i) for i in ref["vertices"]]
    pressure = [float(np.asarray(r["signed_pressure_Pa"])[ids] @ ref["weights"])
                for r in ref["samples"]]
    return dict(shape=shape, point_m=point, vertices=ref["vertices"], weights=ref["weights"],
                signed_Pa=pressure, switch_s=ref["switch_s"])


if __name__ == "__main__":
    for shape in product((2, 4), (2, 4), (1, 2)):
        print(json.dumps(compare(shape)), flush=True)

"""Compare front locations along the same physical edge across P1 meshes."""
import json
from itertools import product

import numpy as np

from os_physics import solve
from .shoe_restart import coupon, reference


def profile(y_m, signed_Pa):
    """Return positive-length contact spans, isolated zeros and neutral spans."""
    y, p = map(lambda a: np.asarray(a, float), (y_m, signed_Pa))
    if (y.ndim != 1 or len(y) < 2 or y.shape != p.shape or np.any(np.diff(y) <= 0)
            or not np.isfinite(y).all() or not np.isfinite(p).all()):
        raise ValueError("strictly increasing finite y and aligned signed pressure required")
    spans, neutral, zeros = [], [], set(y[p == 0].tolist())
    for a, b, left, right in zip(y, y[1:], p, p[1:]):
        if left == right == 0:
            neutral.append([a, b])
        if max(left, right) <= 0:
            continue
        if min(left, right) < 0:
            root = a+(b-a)*left/(left-right)
            zeros.add(root)
            if left < 0:
                a = root
            else:
                b = root
        if left > 0 and spans and spans[-1][1] == a:
            spans[-1][1] = b
        else:
            spans.append([a, b])
    return dict(contact_m=spans, neutral_m=neutral,
                isolated_m=sorted(zeros-{v for pair in neutral for v in pair}),
                length_m=sum(b-a for a, b in spans))


def compare(shape, steps=4):
    result = dict(shape=shape, steps=steps)
    model, node = coupon(*shape)
    mesh = model["structure"]
    x = np.array(mesh["nodes_m"])

    def edge(r):
        ids = np.asarray(r["nodes"])
        p = np.asarray(r["signed_pressure_Pa"])
        sel = np.flatnonzero(x[ids, 2] == 0)
        sel = sel[np.argsort(x[ids[sel], 1])]
        return profile(x[ids[sel], 1], p[sel])

    try:
        ref = reference(mesh, gap_m=5.15e-6, watch=node)
        result.update(reference=edge(ref), switch_s=ref["switch_s"])
    except RuntimeError as exc:
        result["reference_failure"] = str(exc)
    try:
        data = solve(dict(model, times_s=np.linspace(0., 1., steps+1).tolist(),
                          snapshot_indices=[0, steps]))
        result["implicit"] = edge(data["intervals"][-1]["stop_feedback"])
    except RuntimeError as exc:
        result["implicit_failure"] = str(exc)
    return result


if __name__ == "__main__":
    for shape in product((2, 4), (2, 4), (1, 2)):
        print(json.dumps(compare(shape)), flush=True)

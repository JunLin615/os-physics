"""Split whole-shoe space/time interaction into stepping and interpolation."""
import json
from math import fsum

from .shoe_alignment import implicit
from .shoe_interaction import contrast
from .shoe_window import request


def split(implicit_pair, matched, dense):
    """Each pair holds coarse and refined indicators in that order."""
    if any(len(pair) != 2 for pair in (implicit_pair, matched, dense)):
        raise ValueError("two meshes required per history")
    for trio in zip(implicit_pair, matched, dense, strict=True):
        a, b, c = trio
        if a["a"] != b["a"] or b["a"] != c["a"]:
            raise ValueError("need a consistent surface on each mesh")
        if a["area_history"]["times_s"] != b["area_history"]["times_s"]:
            raise ValueError("need matched implicit and reference times")
    rows = {name: contrast([*first, *last]) for name, first, last in
            (("stepping", implicit_pair, matched), ("sampling", matched, dense),
             ("total", implicit_pair, dense))}
    # Polarization of squared L2 differences of the spatial contrasts.
    cross = fsum(sign*rows[name]["squared_interaction_m2_s"]
                 for name, sign in (("total", 1), ("stepping", -1), ("sampling", -1)))
    error = fsum(row["summed_quadrature_estimate_m2_s"] for row in rows.values())
    return dict(**rows, twice_inner_product_m2_s=cross, cross_quadrature_estimate_m2_s=error)


def study(counts=(1, 2), dense=4, meshes=((2,2,1), (2,2,2)), window=(.25,.75),
          gap_um=5.04, seed_Pa=0.):
    if (len(meshes) != 2 or type(dense) is not int or dense < 1 or not counts
            or any(type(k) is not int or k < 1 or dense % k for k in counts)):
        raise ValueError("need two meshes and positive counts dividing dense")
    refs = []
    for shape in meshes:
        try:
            refs.append(request(shape, dense, window, gap_um))
        except (RuntimeError, ValueError, ArithmeticError) as error:
            yield dict(stage="reference", shape=shape, unresolved=str(error))
            return
    for steps in counts:
        row = dict(steps=steps, dense=dense, meshes=meshes, window_s=window,
                   gap_um=gap_um, seed_Pa=seed_Pa)
        matched, results = [], []
        try:
            for shape, ref in zip(meshes, refs):
                history = ref["area_history"].copy()
                for key in ("times_s", "signed_pressure_Pa"):
                    history[key] = history[key][::dense//steps]
                matched.append(dict(ref, area_history=history))
                results.append(implicit(shape, history["times_s"], window, gap_um, seed_Pa))
            row.update(split(results, matched, refs))
        except (RuntimeError, ValueError, ArithmeticError) as error:
            row["unresolved"] = str(error)
        yield row


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False), flush=True)

"""Screen synthetic stop clearances against tilt and compression budgets."""
import argparse
import json
import math

if __package__:
    from .fixture_patch import scan
else:
    from fixture_patch import scan


def screen(gaps_nm, tilt_limit_rad, force_limit_N, error_K=.02, plane=1, layers=(1,2), depth=1):
    if not gaps_nm or any(not 0 <= g < math.inf for g in gaps_nm):
        raise ValueError("provide nonnegative finite clearances in nm")
    if not layers or any(type(n) is not int or n < 1 for n in (*layers, plane)):
        raise ValueError("need positive mesh counts")
    if type(depth) is not int or not 0 <= depth <= 5:
        raise ValueError("integration depth must be 0 to 5")
    if not 0 < tilt_limit_rad < math.inf or not 0 < force_limit_N < math.inf:
        raise ValueError("provide positive finite tilt and force limits")
    candidates = []
    for gap in gaps_nm:
        rows = []
        for n in layers:
            study = scan(error_K, gap_nm=gap, plane=plane, layers=n, depth=depth)
            for pair in study["samples"]:
                for law in ("uniform", "local"):
                    state = pair[law]
                    tilt, force = state["tilt_rad"], state["compression_N"]
                    if not math.isfinite(tilt) or not math.isfinite(force):
                        raise ArithmeticError("nonfinite fixture observation")
                    rows.append(dict(layers=n, bath_K=pair["bath_K"], law=law,
                                     tilt_rad=tilt, compression_N=force,
                                     tilt_margin_rad=tilt_limit_rad-abs(tilt),
                                     force_margin_N=force_limit_N-force))
        # Different laws, temperatures or meshes can govern each constraint.
        i = min(range(len(rows)), key=lambda k: rows[k]["tilt_margin_rad"])
        j = min(range(len(rows)), key=lambda k: rows[k]["force_margin_N"])
        candidates.append(dict(gap_nm=gap, samples=rows, worst_tilt_index=i, worst_force_index=j,
                               meets_samples=rows[i]["tilt_margin_rad"] >= 0 and rows[j]["force_margin_N"] >= 0))
    return dict(plane=plane, depth=depth, error_K=error_K, tilt_limit_rad=tilt_limit_rad,
                force_limit_N=force_limit_N, candidates=candidates)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gaps-nm", nargs="+", type=float, default=[16.5,17.23,18.])
    parser.add_argument("--tilt-limit-rad", type=float, default=20e-9)
    parser.add_argument("--force-limit-N", type=float, default=.023)
    parser.add_argument("--error-K", type=float, default=.02)
    parser.add_argument("--plane", type=int, default=1)
    parser.add_argument("--layers", nargs="+", type=int, default=[1,2])
    parser.add_argument("--depth", type=int, default=1)
    print(json.dumps(screen(**vars(parser.parse_args())), allow_nan=False))

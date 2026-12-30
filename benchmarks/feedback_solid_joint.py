"""Joint space/time differences on common nodes of four photothermal solves."""
import argparse
import json

import numpy as np

from .feedback_solid_shared_start import graded_prism, study


def common_history(paths):
    """Compare computed front-centre temperatures at shared accepted times."""
    traces = [dict(zip(p["times_s"], p["midpoint_K"])) for p in paths]
    if any(len(t) != len(p["times_s"]) for t, p in zip(traces, paths)):
        return dict(unresolved="collapsed times")
    times = sorted(set.intersection(*(set(t) for t in traces)))
    if len(times) < 2:
        return dict(unresolved="no common positive time")
    a, b, c, d = np.array([[trace[t] for t in times] for trace in traces])
    rows = dict(time_coarse=b-a, time_fine=d-c, depth_coarse=c-a, depth_fine=d-b,
                interaction=(d-c)-(b-a), joint=d-a)
    aligned = [paths[j]["times_s"] == paths[j+2]["times_s"] for j in (0, 1)]
    nested = [paths[j]["times_s"] == paths[j+1]["times_s"][::2] and
              len(paths[j+1]["times_s"]) == 2*len(paths[j]["times_s"])-1
              for j in (0, 2)]
    return dict(times_s=times, accepted_counts=list(map(len, traces)),
                aligned_depth_pairs=aligned, nested_time_pairs=nested,
                differences_K={key: value.tolist() for key, value in rows.items()},
                peak_times_s={key: times[int(abs(value).argmax())] for key, value in rows.items()})


def compare(runs, path):
    fields = []
    for run in runs:
        if "unresolved" in run:
            return dict(unresolved=run["unresolved"])
        row = run["paths"][path]
        if "unresolved" in row:
            return dict(unresolved=row["unresolved"])
        nodes = graded_prism(run["n"], run["depth"], 1., run["vertical"])["structure"]["nodes_m"]
        fields.append({tuple(nodes[i]): value for i, value in
                       zip(run["free_nodes"], row["free_rises_K"])})
    points = sorted(set.intersection(*(set(f) for f in fields)))
    if not points:
        return dict(unresolved="no identical free coordinates")
    a, b, c, d = np.array([[f[x] for x in points] for f in fields])
    changes = dict(time_coarse=b-a, time_fine=d-c, depth_coarse=c-a,
                   depth_fine=d-b, interaction=(d-c)-(b-a), joint=d-a)
    result = dict(common_nodes_m=points, counts=list(map(len, fields)),
                  differences_K={key: values.tolist() for key, values in changes.items()},
                  max_abs_K={key: float(abs(v).max()) for key, v in changes.items()})
    result["same_time_grid"] = [runs[j]["paths"][path]["times_s"] ==
                                runs[j+1]["paths"][path]["times_s"] for j in (0, 2)]
    result["midpoint"] = common_history([r["paths"][path] for r in runs])
    if any(len(r["paths"][path]["matches"]) != 1 for r in runs):
        result["selection_unresolved"] = "at least one final field lacks a unique match"
    return result


def joint(n=4, depth=2, blocks=1, **kwargs):
    runs = []
    for layers in (depth, 2*depth):
        for count in (blocks, 2*blocks):
            try:
                row = study(n=n, depth=layers, blocks=count, **kwargs)
            except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as exc:
                row = dict(unresolved=str(exc))
            runs.append(dict(row, n=n, depth=layers, blocks=count))
    return dict(runs=runs, comparisons=[compare(runs, i) for i in range(2)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name, default in (("n", 4), ("depth", 2), ("blocks", 1), ("duration", .0001),
                          ("tolerance", .01), ("rise", 11.), ("skew", 2.), ("watts", 2.8)):
        parser.add_argument("--"+name, type=type(default), default=default)
    parser.add_argument("--levels", type=int, default=6)
    print(json.dumps(joint(**vars(parser.parse_args())), allow_nan=False))

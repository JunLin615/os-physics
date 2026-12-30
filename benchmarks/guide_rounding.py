"""Replay selected floating-point intermediates of the three guide examples."""
import argparse
from collections import Counter
from contextlib import ExitStack
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
import scipy

from os_physics import _guide_stress as stress, solve, stop_guide, stop_guide_path

STAGES = ("gauss", "response", "trial", "cells", "projection", "snapshot")


def trace(case, frozen=(), reference=None):
    """Run single-threaded. Count differences *before* replacing each output."""
    model = {"stop_guide": stop_guide, "stop_guide_path": stop_guide_path}[case["kind"]]
    inputs = np.array(json.dumps(case, sort_keys=True))
    if reference is not None and ("case" not in reference or inputs != reference["case"]):
        raise ValueError("incompatible guide case")
    arrays = {}
    calls, changed, signs = Counter(), Counter(), Counter()

    largest_flip = Counter()
    snapshot_changed = Counter()

    def wrapper(function, stage):

        def invoke(*args, **kwargs):
            result = function(*args, **kwargs)
            key = f"{stage}_{calls[stage]}_"
            calls[stage] += 1
            values = result if isinstance(result, tuple) else (result,)
            output = []
            for i, value in enumerate(values):
                label = key+str(i)
                a = np.asarray(value)
                arrays[label] = a.copy()
                if reference is not None:
                    if label not in reference:
                        raise ValueError(f"missing trace entry {label}, use the same source revision")
                    b = reference[label]
                    if b.shape != a.shape or b.dtype != a.dtype:
                        raise ValueError(f"incompatible array {label}")
                    changed[stage] += int(np.count_nonzero(a != b))
                    flip = np.sign(a) != np.sign(b)
                    signs[stage] += int(np.count_nonzero(flip))
                    if np.any(flip):
                        largest_flip[stage] = max(largest_flip[stage], float(abs(a[flip]).max()),
                                                   float(abs(b[flip]).max()))
                    if stage == "snapshot":
                        part = ("mean", "moments", "compliance", "variance", "upper")[i]
                        snapshot_changed[part] += int(np.count_nonzero(a != b))
                    if stage in frozen:
                        # Preserve the local array strides for downstream BLAS.
                        if a.ndim:
                            np.copyto(a, b)
                        else:
                            value = b[()]
                output.append(value)
            return tuple(output) if isinstance(result, tuple) else output[0]
        return invoke

    def intercept(module, name, stage):
        return patch.object(module, name, wrapper(getattr(module, name), stage))

    def space(*args, **kwargs):
        x, scale, remainder = stress.space(*args, **kwargs)
        return x, scale, wrapper(remainder, "projection")

    with ExitStack() as stack:
        stack.enter_context(intercept(stress.legendre, "leggauss", "gauss"))
        stack.enter_context(intercept(stress, "responses", "response"))
        stack.enter_context(intercept(stress, "_iterate", "trial"))
        stack.enter_context(intercept(stress, "_cells", "cells"))
        stack.enter_context(patch.object(model, "space", space))
        stack.enter_context(intercept(model, "snapshot", "snapshot"))
        out = solve(case)
    arrays["case"] = inputs
    arrays["result"] = np.array(json.dumps(out, sort_keys=True))
    summary = dict(frozen=list(frozen), changed=dict(changed), sign_changes=dict(signs),
                   max_abs_at_sign_change=dict(largest_flip), snapshot_changed=dict(snapshot_changed))
    if reference is not None:
        if set(reference) != set(arrays):
            raise ValueError("incompatible guide run")
        baseline = json.loads(str(reference["result"]))
        summary["same_result"] = out == baseline
        summary["impulse_delta_N_s"] = (np.array(out["impulse_N_s"])-baseline["impulse_N_s"]).tolist()
    return arrays, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("--all-stages", action="store_true")
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--save", type=Path)
    action.add_argument("--compare", type=Path)
    args = parser.parse_args()
    case = json.loads(args.case.read_text())
    print(np.__version__, scipy.__version__, args.case)
    if args.save:
        arrays, _ = trace(case)
        with args.save.open("xb") as file:
            np.savez(file, **arrays)
    else:
        with np.load(args.compare, allow_pickle=False) as archive:
            ref = dict(archive)
        for count in (range(len(STAGES)+1) if args.all_stages else (0, 2, 5, 6)):
            _, summary = trace(case, STAGES[:count], ref)
            print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()

"""Exchange a single implicit warm-shoe iterate between numerical stacks."""
import argparse
import json
from itertools import product
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.shoe_separatrix import request
from os_physics import solve, solid, _cut_stop
from os_physics.project import loads


def trace(reference=None, through=0, *, swap_bulk=False):
    """Instrument the loose one-pass trial. Replay only a matching solve prefix."""
    data = loads(json.dumps(request(.01)))
    record = dict(case=data, solves=[])
    if reference is not None and (data != reference["case"] or not 0 <= through <= len(reference["solves"])):
        raise ValueError("incompatible case or prefix")
    assemble, factor = solid._assemble, _cut_stop.factor

    # The final field is assembled again, outside the feedback iterate.
    count = 0

    def capture(*args, **kwargs):
        nonlocal count
        count += 1
        x, k, f, free, _, _ = result = assemble(*args, **kwargs)
        if count > 1:
            return result
        if swap_bulk:
            if reference["free"] != free.tolist() or reference["load"] != f.tolist():
                raise ValueError("different free coordinates or loads")
            k = csr_matrix(reference["bulk"])
            result = (x, k, f, free, *result[4:])
        record.update(bulk=k.toarray().tolist(), load=f.tolist(), free=free.tolist())
        return result

    def instrument(a, hint):
        direct = factor(a, hint)
        if count != 1:
            return direct

        def apply(rhs):
            step = direct(rhs)
            item = dict(matrix=a.toarray().tolist(), rhs=rhs.tolist(), step=step.tolist())
            index = len(record["solves"])
            if index < through:
                original = reference["solves"][index]
                if (record["free"] != reference["free"] or item["matrix"] != original["matrix"]
                        or item["rhs"] != original["rhs"]):
                    raise ValueError("different constrained matrix, coordinates or right-hand side")
                step = np.asarray(original["step"], float)
                item["step"] = step.tolist()
            record["solves"].append(item)
            return step
        return apply

    with patch.object(solid, "_assemble", capture), patch.object(_cut_stop, "factor", instrument):
        output = solve(data)
    if len(record["solves"]) < through:
        raise ValueError("missing mechanical solve")
    row, = output["intervals"]
    feedback = row["stop_feedback"]
    mismatch, = feedback["trace_Pa"]
    return dict(record, temperature_K=output["temperature_K"],
                pressures_Pa=feedback["signed_pressure_Pa"], mismatch_Pa=mismatch,
                accepts_stress_test=mismatch <= 3e-8)


def audit(reference):
    local = trace()
    if local["case"] != reference["case"]:
        raise ValueError("different case")
    result = dict(equal={key: local[key] == reference[key]
                         for key in ("temperature_K", "bulk", "load", "free", "solves", "pressures_Pa")},
                  local_Pa=local["mismatch_Pa"], reference_Pa=reference["mismatch_Pa"], prefixes=[])
    for i, swap in product(range(len(reference["solves"])+1), (False, True)):
        if i == 0 and not swap:
            continue
        try:
            exchanged = trace(reference, i, swap_bulk=swap)
            first = exchanged["solves"][0]
            original = reference["solves"][0]
            result["prefixes"].append(dict(bulk=swap, through=i, mismatch_Pa=exchanged["mismatch_Pa"],
                                           first_equal={k: first[k] == original[k] for k in first},
                                           accepts=exchanged["accepts_stress_test"]))
        except (ValueError, RuntimeError, ArithmeticError) as exc:
            result["prefixes"].append(dict(bulk=swap, through=i, unresolved=str(exc)))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(loads(args.reference.read_text())) if args.reference else trace(),
                     allow_nan=False))

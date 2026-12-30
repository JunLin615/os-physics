"""Separate two pulse replays' seed and rebalanced differences."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from os_physics.project import loads


def split(a,b,c,d):
    """Trial minus reference on the seed (a,b) and final paths (c,d)."""
    if any(type(x) not in (float,int) for x in (a,b,c,d)):
        raise ValueError("finite numeric readings required")
    seed = Q(b)-Q(a)
    final = Q(d)-Q(c)
    return dict(seed=seed,rebalance=final-seed,final=final)


def transitions(left,right):
    """Compare unique material/time keys. Leave duplicate keys unmatched."""
    from collections import defaultdict

    def index(rows):
        groups = defaultdict(list)
        for row in rows:
            key = (row["source_bin"],row["allocation_bin"],tuple(row["shoe_yz_m"]),
                   tuple(row["nodes"]),tuple(row["fraction"]))
            groups[key].append(row)
        return groups

    before,after = index(left),index(right)
    keys = sorted(k for k in before.keys() & after.keys()
                  if len(before[k]) == len(after[k]) == 1)
    matched = set(keys)

    def unmatched(groups):
        return sorted(row["piece"] for k,rows in groups.items() if k not in matched for row in rows)

    changes = {}
    for name in ("original","active_over","full_over","over_after_work_rounding",
                 "over_after_cumulative_rounding"):
        hits = []
        for k in keys:
            a,b = before[k][0],after[k][0]
            if a[name] != b[name]:
                hits.append(dict(reference_piece=a["piece"],trial_piece=b["piece"],
                                 before=a[name],after=b[name]))
        changes[name] = hits
    return dict(matched=len(keys),unmatched_reference=unmatched(before),
                unmatched_trial=unmatched(after),changes=changes)


def compare(reference,trial):
    """Compare two runs known to start from the same mechanical seed."""
    def read(report):
        settings = dict(report["inputs"])
        flags = {k:settings.pop(k,False) for k in ("insulated","midpoint")}
        if (not report["weighted"] or report["cap_chord"] or not settings.get("segment_pulses")
                or not report["history"] or any(type(v) is not bool for v in flags.values())):
            raise ValueError("expected weighted segment pulse reports")
        seed,last = report["baseline"],report["history"][-1]
        if not (len(seed["pulse_history"]) == len(last["pulse_history"])
                == len(last["pair_exceeded"])-1 > 0):
            raise ValueError("expected one observation per leg")
        info = dict(**flags,converged=report["converged"],passes=len(report["history"]),
                    pair_exceeded=last["pair_exceeded"],updated_N=last["updated_N"],
                    update_K=last["update_K"],tolerance_N=report["tolerance_N"],
                    tolerance_K=report["tolerance_K"])
        for label,row in (("seed",seed),("final",last)):
            info[label] = {k:row[k] for k in ("pieces","missing","over_capacity",
                                              "storage_error_J","outflow_defect_J")}
        return (settings,report["reentry"]),info,seed,last

    left,ref,a,c = read(reference)
    right,new,b,d = read(trial)
    if left != right:
        raise ValueError("match all grid, strip and reentry settings")

    def contrast(rows,keys):
        return {k:split(*(r[k] for r in rows)) for k in keys}

    rows = a,b,c,d
    keys = ("shoe_source_J","platen_source_J","storage_J",
            "shoe_mean_K","shoe_change_y_K","platen_mean_K","platen_change_y_K")
    legs = [contrast(group,keys) for group in zip(*(r["pulse_history"] for r in rows),strict=True)]
    result = dict(reference=ref,trial=new,legs=legs,**contrast(rows,("work_J","out_J")))
    if all("capacity_audit" in row for row in rows):
        def audit(x,y):
            return transitions(x["capacity_audit"]["records"],y["capacity_audit"]["records"])
        result["capacity_changes"] = dict(seed=audit(a,b),final=audit(c,d))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference",type=Path)
    parser.add_argument("trial",type=Path)
    options = parser.parse_args()
    result = compare(*(loads(path.read_text(encoding="utf8"))
                       for path in (options.reference,options.trial)))
    print(json.dumps(result,default=float,allow_nan=False))

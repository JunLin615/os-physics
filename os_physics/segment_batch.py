"""Share a segment budget across independent single-writer journals."""
import argparse
from collections import deque
import json
from pathlib import Path
import sqlite3
from time import perf_counter

from . import project, segment_store
from .frontier_store import _Clock, _digest, _dump, _open


def run(journals, *, revision, fields, budget=None, time_budget_s=None,
        replay=False, previous=None):
    """Resume in round robin order. A previous report opts into local checks."""
    start = perf_counter()
    clock = _Clock(time_budget_s)
    if budget is not None and (type(budget) is not int or budget<0):
        raise ValueError("give a nonnegative segment budget")
    if not journals or not fields:
        raise ValueError("give named journals and common scalar fields")
    names = list(journals)
    if any(not isinstance(k,str) or not k.strip() for k in names):
        raise ValueError("use nonempty journal names")
    files = [Path(path).stat() for path in journals.values()]
    if len({(s.st_dev,s.st_ino) for s in files})!=len(files):
        raise ValueError("give separate files")
    options = dict(revision=revision,fields=fields,replay=replay)
    tag = _digest(_dump(dict(names=names,**options)))
    if previous is not None and previous["batch"]!=tag:
        raise ValueError("batch options changed")
    rows = {}
    analysis = None
    for k,path in journals.items():
        with _open(path) as db:
            spec,_ = segment_store._header(db)
        if analysis is not None and spec["analysis"]!=analysis:
            raise ValueError("compare one analysis at a time")
        analysis = spec["analysis"]
        token = None if previous is None else previous["rows"][k]["checkpoint"]
        state = segment_store.advance(path,budget=0,checkpoint=token,**options)
        rows[k] = dict(state,source=spec["source"],error=None)
    pending = deque(k for k in names if not rows[k]["complete"])
    if previous and previous["next"] in pending:
        pending.rotate(-pending.index(previous["next"]))
    attempts = 0
    while pending and attempts!=budget and not clock.expired():
        k = pending.popleft()
        row = rows[k]
        attempts += 1
        try:
            result = segment_store.advance(journals[k],budget=1,checkpoint=row["checkpoint"],**options)
        except (ValueError,TypeError,KeyError,IndexError,RuntimeError,ArithmeticError) as exc:
            row["error"] = str(exc)
            continue
        rows[k] = dict(result,source=row["source"],error=None,advanced=row["advanced"]+1,
                       elapsed_s=row["elapsed_s"]+result["elapsed_s"])
        if not result["complete"]:
            pending.append(k)
    completed = [k for k in names if rows[k]["complete"] and rows[k]["processed"]==rows[k]["total"]]
    observed = {}
    for f in fields:
        if completed:
            def peak(k):
                return rows[k]["summary"][f]["max"]
            key = max(completed,key=lambda k:peak(k)["value"])
            observed[f] = dict(case=key,**peak(key))
    return dict(batch=tag,analysis=analysis,replay=replay,revision=revision,attempts=attempts,
                advanced=sum(r["advanced"] for r in rows.values()),rows=rows,
                complete=len(completed)==len(names),completed=completed,observed_peaks=observed,
                next=pending[0] if pending else None,elapsed_s=perf_counter()-start)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("journals",type=Path)
    parser.add_argument("--revision",required=True)
    parser.add_argument("--field",dest="fields",action="append",required=True)
    parser.add_argument("--budget",type=int)
    parser.add_argument("--time-budget-s",type=float)
    parser.add_argument("--replay",action="store_true")
    parser.add_argument("--from-report",dest="previous",type=Path)
    options = vars(parser.parse_args())
    try:
        for k in ("journals","previous"):
            if options[k] is not None:
                options[k] = project.loads(options[k].read_text(encoding="utf8"))
        result = run(**options)
        print(json.dumps(result,allow_nan=False))
        if any(r.get("error") for r in result["rows"].values()):
            raise SystemExit(2)
    except (OSError,sqlite3.Error,KeyError,TypeError,ValueError,IndexError,RuntimeError) as exc:
        parser.error(str(exc))


if __name__=="__main__":
    main()

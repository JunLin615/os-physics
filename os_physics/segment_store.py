"""Single-writer restart and exact replay of segmented solid histories."""
import argparse
import json
from pathlib import Path
import sqlite3
from time import perf_counter

from . import project
from .frontier_store import _Clock, _digest, _dump, _open
from .study import read

_KEYS = {"solid_pulse": ("segments", "steps"), "follower_solid": ("steps", "history")}


def create(path, case, *, analysis, source, revision, schedule=None):
    """Archive an iterable of segments once. Pass a static case for external schedules."""
    if analysis not in _KEYS or not all(isinstance(v,str) and v.strip() for v in (source,revision)):
        raise ValueError("give supported analysis, source and revision")
    name = _KEYS[analysis][0]
    base = dict(case)
    if schedule is None:
        schedule = base.pop(name)
    elif name in base:
        raise ValueError("specify the schedule only once")
    spec = dict(format="os-physics/segments-1",analysis=analysis,source=source,revision=revision,
                environment=project._environment(),base=base)
    with Path(path).open("xb"):
        pass
    with _open(path,True) as db, db:
        db.execute("BEGIN")
        db.execute("CREATE TABLE header(raw TEXT, digest TEXT)")
        db.execute("CREATE TABLE plan(i INTEGER PRIMARY KEY, raw TEXT, digest TEXT)")
        db.execute("CREATE TABLE results(i INTEGER PRIMARY KEY, raw TEXT, digest TEXT)")
        count = 0
        chain = _digest(_dump(spec))
        for item in schedule:
            if not isinstance(item,dict):
                raise ValueError("each segment must be an object")
            raw = _dump(item)
            chain = _digest(chain+raw)
            db.execute("INSERT INTO plan VALUES(?,?,?)",(count,raw,chain))
            count += 1
        if not count:
            raise ValueError("empty schedule")
        raw = _dump(dict(**spec,count=count,plan_sha256=chain))
        db.execute("INSERT INTO header VALUES(?,?)",(raw,_digest(raw)))
    return count


def _header(db):
    raw,key = db.execute("SELECT raw,digest FROM header").fetchone()
    if _digest(raw)!=key:
        raise ValueError("case checksum mismatch")
    spec = json.loads(raw)
    if spec["format"]!="os-physics/segments-1":
        raise ValueError("unknown journal")
    return spec,key


def _saved(db,key,i):
    entry = db.execute("SELECT raw,digest FROM results WHERE i=?",(i,)).fetchone()
    if not entry or _digest(key+str(i)+entry[0])!=entry[1]:
        raise ValueError(f"absent or damaged result {i}")
    return json.loads(entry[0])


def sample(path,index,*,fields=()):
    """Read a verified individual segment, with zero-based local output indices."""
    if type(index) is not int or index<0:
        raise ValueError("use a nonnegative index")
    with _open(path) as db:
        spec,key = _header(db)
        row = _saved(db,key,index)
        if fields:
            row["result"] = {f:read(row["result"],f) for f in fields}
        return dict(index=index,analysis=spec["analysis"],revision=spec["revision"],
                    source=spec["source"],journal_sha256=key,**row)


def advance(path, *, revision, budget=None, time_budget_s=None, replay=False):
    """Verify the archived plan and committed prefix, then extend or recompute it."""
    start = perf_counter()
    clock = _Clock(time_budget_s)
    if budget is not None and (type(budget) is not int or budget<0):
        raise ValueError("use a nonnegative segment budget")
    with _open(path,not replay) as db:
        spec,key = _header(db)
        if spec["revision"]!=revision or project._environment()!=spec["environment"]:
            raise ValueError("revision or runtime changed")
        name = spec["analysis"]
        sequence,history = _KEYS[name]
        total = spec.pop("count")
        expected = spec.pop("plan_sha256")
        chain = _digest(_dump(spec))
        done = db.execute("SELECT count(*) FROM results").fetchone()[0]
        if done>total:
            raise ValueError("unexpected extra results")
        restart = None
        cumulative = 0.
        count = 0
        for i,raw,token in db.execute("SELECT i,raw,digest FROM plan ORDER BY i"):
            chain = _digest(chain+raw)
            if i!=count or chain!=token:
                raise ValueError(f"damaged schedule at {count}")
            count += 1
            if i<done:
                row = _saved(db,key,i)
                cumulative += row["solve_s"]
                if not replay:
                    restart = row["result"]["restart"]
        if count!=total or chain!=expected:
            raise ValueError("incomplete schedule")
        first,last = (0,done) if replay else (done,total)
        advanced = 0
        for i in range(first,last):
            if advanced==budget or clock.expired():
                break
            raw = db.execute("SELECT raw FROM plan WHERE i=?",(i,)).fetchone()[0]
            case = dict(spec["base"], **{sequence:[json.loads(raw)]})
            if restart is not None:
                case.pop("initial",None)
                case["restart"] = restart
            tick = perf_counter()
            try:
                result = project.run(case,name)
            except (ValueError,RuntimeError,TypeError,KeyError,ArithmeticError,IndexError) as exc:
                raise ValueError(f"{name} segment {i} pending: {exc}") from exc
            seconds = perf_counter()-tick
            restart = result["restart"]
            if replay:
                if result != _saved(db,key,i)["result"]:
                    raise ValueError(f"replay differs at segment {i}")
            else:
                row = _dump(dict(result=result,solve_s=seconds,time_s=result[history][-1]["time_s"]))
                with db:
                    db.execute("INSERT INTO results VALUES(?,?,?)",(i,row,_digest(key+str(i)+row)))
                cumulative += seconds
            advanced += 1
        return dict(total=total,committed=done if replay else done+advanced,
                    advanced=advanced,replay=replay,complete=first+advanced==last,
                    archived_solve_s=cumulative,elapsed_s=perf_counter()-start,
                    bytes=Path(path).stat().st_size,journal_sha256=key)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action",required=True)
    for name in ("start","resume","replay","sample"):
        cmd = actions.add_parser(name)
        cmd.add_argument("path")
        if name=="sample":
            cmd.add_argument("index",type=int)
            cmd.add_argument("--field",dest="fields",action="append",default=[])
            continue
        if name=="start":
            cmd.add_argument("input",type=Path)
            cmd.add_argument("--schedule",type=Path,help="one segment per JSON line")
            cmd.add_argument("--analysis",choices=_KEYS,required=True)
            cmd.add_argument("--source",required=True)
        cmd.add_argument("--revision",required=True)
        cmd.add_argument("--budget",type=int)
        cmd.add_argument("--time-budget-s",type=float)
    args = vars(parser.parse_args())
    action = args.pop("action")
    try:
        if action=="start":
            case = project.loads(args.pop("input").read_text(encoding="utf8"))
            path = args.pop("schedule")
            options = dict(analysis=args.pop("analysis"),source=args.pop("source"),revision=args["revision"])
            if path:
                with path.open(encoding="utf8") as lines:
                    create(args["path"],case,schedule=map(project.loads,lines),**options)
            else:
                create(args["path"],case,**options)
        out = sample(**args) if action=="sample" else advance(**args,replay=action=="replay")
        print(json.dumps(out,allow_nan=False))
    except (OSError,sqlite3.Error,KeyError,TypeError,ValueError,IndexError,RuntimeError) as exc:
        parser.error(str(exc))


if __name__=="__main__":
    main()

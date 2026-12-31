"""Transactional, single-writer storage for indexed design studies."""
from contextlib import closing
from hashlib import sha256
from itertools import zip_longest
import json
from pathlib import Path
import sqlite3

from .study import _Grid


def _dump(value):
    return json.dumps(value, allow_nan=False, separators=(",", ":"))


def _digest(raw):
    return sha256(raw.encode()).hexdigest()


def _environment():
    import platform
    from importlib.metadata import version
    return dict(python=platform.python_version(), implementation=platform.python_implementation(),
                system=platform.system(), machine=platform.machine(),
                packages={p: version(p) for p in ("numpy", "scipy", "mpmath")})


def _open(path, writable=False):
    mode = "rw" if writable else "ro"
    return closing(sqlite3.connect(Path(path).resolve().as_uri()+"?mode="+mode, uri=True))


def _header(db):
    raw, key, count = db.execute("SELECT description, digest, completed FROM study").fetchone()
    if _digest(raw) != key:
        raise ValueError("study checksum mismatch")
    data = json.loads(raw)
    if data["format"] != "os-physics/frontier-1" or not 0 <= count <= data["total"]:
        raise ValueError("invalid frontier journal")
    return data, key, count


def advance(path, *, source, revision, resume=False, budget=None, shard=None, **job):
    """Commit at most budget additional evaluations, including failed solves."""
    if not all(isinstance(s,str) and s.strip() for s in (source,revision)):
        raise ValueError("provide source and revision")
    if budget is not None and (type(budget) is not int or budget < 0):
        raise ValueError("budget counts additional evaluations")
    grid = _Grid(**job)
    start, end = 0, grid.size
    extra = {}
    if shard is not None:
        start,end = shard
        if type(start) is not int or type(end) is not int or not 0 <= start < end <= grid.size:
            raise ValueError("give a nonempty half-open shard within the study")
        extra["shard"] = [start,end]
    raw = _dump(dict(format="os-physics/frontier-1", source=source, revision=revision,
                     job=job, total=end-start, environment=_environment(), **extra))
    key = _digest(raw)
    if not resume:
        Path(path).touch(exist_ok=False)
    with _open(path, True) as db:
        if not resume:
            with db:
                db.execute("BEGIN")
                db.execute("CREATE TABLE study (description TEXT, digest TEXT, completed INTEGER)")
                db.execute("INSERT INTO study VALUES (?,?,0)", (raw,key))
                db.execute("CREATE TABLE samples (idx INTEGER PRIMARY KEY, result TEXT, digest TEXT)")
        data, saved, count = _header(db)
        if "environment" not in data:
            legacy = json.loads(raw)
            del legacy["environment"]
            key = _digest(_dump(legacy))
        elif data["environment"] != _environment():
            raise ValueError("solver environment changed")
        if saved != key:
            raise ValueError("study, order, source or revision changed")
        stop = end-start if budget is None else min(end-start,count+budget)
        for i in range(count,stop):
            j = start+i
            row = _dump(dict(index=j, **grid.point(j), result=grid.evaluate(j)))
            with db:
                db.execute("INSERT INTO samples VALUES (?,?,?)",(i,row,_digest(key+row)))
                db.execute("UPDATE study SET completed=?", (i+1,))
        return dict(completed=stop, added=stop-count, total=end-start, **extra)


def _rows(db, key, start, end):
    records = db.execute("SELECT idx,result,digest FROM samples WHERE idx>=? AND idx<? ORDER BY idx",
                         (start,end))
    for i in range(start,end):
        item = next(records,None)
        if not item or item[0] != i or _digest(key+item[1]) != item[2]:
            raise ValueError(f"missing sample or checksum mismatch at {i}")
        yield json.loads(item[1])


def page(path, start=0, limit=100):
    """Read a bounded page of committed cases without scanning earlier results."""
    if type(start) is not int or start < 0 or type(limit) is not int or limit < 1:
        raise ValueError("use nonnegative start and positive limit")
    with _open(path) as db:
        data, key, count = _header(db)
        if start > count:
            raise ValueError("cursor past committed prefix")
        end = min(count,start+limit)
        return dict(source=data["source"], revision=data["revision"], completed=count,
                    environment=data.get("environment"), shard=data.get("shard"),
                    total=data["total"], next=end, rows=list(_rows(db,key,start,end)))


def merge(path, parts):
    """Publish a verified complete partition as a new ordinary journal."""
    import os
    from tempfile import TemporaryDirectory

    target = Path(path).resolve()
    if not parts or isinstance(parts,(str,bytes)):
        raise ValueError("provide shard paths")
    ranges = []
    description = None
    for part in parts:
        with _open(part) as db:
            data,key,count = _header(db)
            if "shard" not in data or count != data["total"]:
                raise ValueError("provide complete shards")
            start,end = data.pop("shard")
            if end-start != count:
                raise ValueError("invalid shard length")
            del data["total"]
            if description is not None and _dump(data) != description:
                raise ValueError("shard studies or environments differ")
            description = _dump(data)
            ranges.append((start,end,part,key))
    position = 0
    ranges.sort(key=lambda r:r[0])
    for start,end,_,_ in ranges:
        if start != position:
            raise ValueError(f"gap or overlap at {position}")
        position = end
    grid = _Grid(**data["job"])
    if position != grid.size or data["environment"] != _environment():
        raise ValueError("incomplete partition or changed environment")
    with TemporaryDirectory(dir=target.parent) as root:
        tmp = Path(root)/"merged.sqlite"
        advance(tmp,source=data["source"],revision=data["revision"],budget=0,**data["job"])
        with _open(tmp,True) as out, out:
            _,dest,_ = _header(out)
            for start,end,part,expected in ranges:
                with _open(part) as db:
                    _,key,count = _header(db)
                    if key != expected or count != end-start:
                        raise ValueError("shard changed during merge")
                    for i,row in enumerate(_rows(db,key,0,count),start):
                        if row["index"] != i or row["select"] != grid.point(i)["select"]:
                            raise ValueError(f"misaligned shard at {i}")
                        raw = _dump(row)
                        out.execute("INSERT INTO samples VALUES (?,?,?)",(i,raw,_digest(dest+raw)))
            out.execute("UPDATE study SET completed=?", (position,))
        os.link(tmp,target)
    return dict(completed=position,total=position,shards=len(ranges))


def report(path):
    """Verify and rank a complete study without solver calls."""
    with _open(path) as db:
        data, key, count = _header(db)
        if "shard" in data or count != data["total"]:
            raise ValueError("incomplete study")
        grid = _Grid(**data["job"])
        return grid.report(r["result"] for r in _rows(db,key,0,count))


def recover(path, index, *, revision):
    """Recompute one committed witness from its stored inputs and declared revision."""
    if type(index) is not int or index < 0:
        raise ValueError("give a nonnegative index")
    with _open(path) as db:
        data,key,count = _header(db)
        if "shard" in data or index >= count or revision != data["revision"]:
            raise ValueError("select a committed sample with matching revision")
        if "environment" in data and data["environment"] != _environment():
            raise ValueError("solver environment changed")
        saved = next(_rows(db,key,index,index+1))
        grid = _Grid(**data["job"])
        case = grid.inputs(grid.point(index))
    from .project import run
    fields = run(case,grid.analysis)
    summary = grid.summary(grid.point(index),case,fields)
    if summary != saved["result"]:
        raise ValueError(f"recomputed summary changed at {index}")
    return dict(saved=saved,source=data["source"],revision=revision,inputs=case,
                environment=data.get("environment"), summary_verified=True,
                analysis=grid.analysis,fields=fields)


def screen(path, *, metrics=None, provisional=False):
    """Rank from disk, with optional new limits/goals on archived readings."""
    from .study import _pareto

    with _open(path) as db:
        data,key,count = _header(db)
        if "shard" in data or (count != data["total"] and not provisional):
            raise ValueError("incomplete study")
        job = data["job"]
        if metrics is None:
            metrics = job["metrics"]
        for name,spec in metrics.items():
            old = job["metrics"].get(name,{})
            if any(spec.get(k) != old.get(k) for k in ("path","unit")):
                raise ValueError("keep stored metric names, paths and units")
        grid = _Grid(**dict(job,metrics=metrics))
        reports = {}
        offset = 0
        width = grid.width // len(grid.meshes)
        for design in grid.designs:
            worst, witnesses = {}, {}
            counts = dict(combinations=0,violated=0,mesh_disagreement=0,incomplete=0)
            remaining = grid.width*len(grid.scenarios)
            for scenario in grid.scenarios:
                # Synchronized cursors compare the same parameters on every mesh.
                streams = [_rows(db,key,i,min(count,i+width))
                           for i in range(offset,offset+grid.width,width)]
                offset += grid.width
                for peers in zip_longest(*streams):
                    group = [item for item in peers if item is not None]
                    remaining -= len(group)
                    bad, unknown = [], []
                    counts["combinations"] += 1
                    for item in group:
                        result = item["result"]
                        index = item["index"]
                        violations, missing = [], []
                        for name,spec in metrics.items():
                            value = result.get("values",{}).get(name)
                            if value is None:
                                missing.append(name)
                                continue
                            if ("min" in spec and value < spec["min"] or
                                    "max" in spec and value > spec["max"]):
                                violations.append(name)
                            if name in grid.directions:
                                sign = grid.directions[name]
                                prev = worst.get(name)
                                if (prev is None or (sign*value,-index) >
                                        (sign*prev["value"],-prev["index"])):
                                    worst[name] = dict(scenario=scenario,value=value,index=index,
                                                       select=item["select"])
                        if violations:
                            bad.append(dict(index=index,violations=violations))
                        if missing:
                            unknown.append(dict(index=index,missing=missing,error=result.get("error")))
                    if bad and len(group) < len(peers):
                        counts["pending_violations"] = counts.get("pending_violations",0)+1
                        witnesses.setdefault("pending_violations",bad)
                    elif bad:
                        kind = "violated" if len(bad)==len(group) else "mesh_disagreement"
                        counts[kind] += 1
                        if kind not in witnesses:
                            witnesses[kind] = dict(indices=[r["index"] for r in group],bad=bad)
                    if unknown:
                        counts["incomplete"] += 1
                        witnesses.setdefault("incomplete",unknown)
            incomplete = counts["incomplete"] > 0 or remaining > 0
            split = counts["mesh_disagreement"] > 0
            status = "violated" if counts["violated"] else "unresolved" if incomplete or split else "feasible"
            row = reports[design] = dict(counts=counts,witnesses=witnesses,observed_worst=worst,
                                         status=status,incomplete=incomplete,mesh_disagreement=split)
            if provisional:
                row["pending_samples"] = remaining
            if not incomplete:
                row["worst"] = worst
        result = _pareto(reports,metrics,grid.directions)
        if provisional:
            # Additional observations can only worsen each observed worst objective.
            contenders = []
            for name,row in reports.items():
                if row["status"] != "unresolved":
                    continue
                blocked = row["already_dominated_by"] = []
                observed = row["observed_worst"]
                if grid.directions.keys() <= observed.keys():
                    for other in result["frontier"]:
                        ref = reports[other]["worst"]
                        gaps = [sign*(ref[k]["value"]-observed[k]["value"])
                                for k,sign in grid.directions.items()]
                        if max(gaps) <= 0 and min(gaps) < 0:
                            blocked.append(other)
                if not blocked:
                    contenders.append(name)
            result.update(completed=count,possible_challengers=contenders,
                          provisional_frontier=result.pop("frontier"))
        return dict(result,source=data["source"],revision=data["revision"],total=data["total"])


def resume(path, *, revision, budget=None):
    """Use the committed study description to continue without resupplying inputs."""
    with _open(path) as db:
        data,_,_ = _header(db)
    return advance(path,source=data["source"],revision=revision,
                   resume=True,budget=budget,shard=data.get("shard"),**data["job"])


def paired(path, reference):
    """Compare objectives at identical loads, meshes and material samples."""
    with _open(path) as db:
        data,key,count = _header(db)
        if "shard" in data or count != data["total"]:
            raise ValueError("incomplete study")
        grid = _Grid(**data["job"])
        if reference not in grid.designs:
            raise ValueError("choose a stored reference design")
        width = count // len(grid.designs)
        start = list(grid.designs).index(reference)*width
        reports = {}
        for number, design in enumerate(grid.designs):
            if design == reference:
                continue
            summaries = reports[design] = {}
            for name in grid.directions:
                summaries[name] = dict(unit=grid.metrics[name]["unit"],better=0,worse=0,
                                       tied=0,missing=0,minimum=None,maximum=None)
            baseline = _rows(db,key,start,start+width)
            trial = _rows(db,key,number*width,(number+1)*width)
            for a,b in zip(baseline,trial,strict=True):
                if a["select"][1:] != b["select"][1:]:
                    raise ValueError("unaligned comparison")
                for name,sign in grid.directions.items():
                    row = summaries[name]
                    x,y = (item["result"].get("values",{}).get(name) for item in (a,b))
                    witness = dict(indices=[a["index"],b["index"]],select=b["select"],
                                   reference=x,candidate=y)
                    if x is None or y is None:
                        row["missing"] += 1
                        row.setdefault("first_missing",witness)
                        continue
                    gain = sign*(x-y)
                    witness["gain"] = gain
                    row["better" if gain>0 else "worse" if gain<0 else "tied"] += 1
                    if row["minimum"] is None or gain < row["minimum"]["gain"]:
                        row["minimum"] = witness
                    if row["maximum"] is None or gain > row["maximum"]["gain"]:
                        row["maximum"] = witness
            for row in summaries.values():
                row["reversal"] = bool(row["better"] and row["worse"])
                row["complete"] = not row["missing"]
        return dict(reference=reference,designs=reports,source=data["source"],revision=data["revision"])


def main():
    import argparse
    import sys
    from .project import loads
    from .study import read

    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action",required=True)
    for action in ("merge","start","resume","page","screen","recover","paired"):
        command = commands.add_parser(action)
        command.add_argument("path",help="local SQLite study")
        if action == "start":
            command.add_argument("--shard",nargs=2,type=int,metavar=("START","END"))
            command.add_argument("input",help="frontier JSON or - for stdin")
            command.add_argument("--source",required=True)
        if action in ("start","resume","recover"):
            command.add_argument("--revision",required=True)
        if action in ("start","resume"):
            command.add_argument("--budget",type=int)
        if action == "merge":
            command.add_argument("parts",nargs="+")
        if action == "paired":
            command.add_argument("reference")
        if action == "page":
            command.add_argument("--start",type=int,default=0)
            command.add_argument("--limit",type=int,default=100)
        if action == "screen":
            command.add_argument("--provisional",action="store_true")
            command.add_argument("--metrics",help="replacement metrics JSON or - for stdin")
        if action == "recover":
            command.add_argument("index",type=int)
        if action in ("page","screen","recover","paired"):
            command.add_argument("--fields",help="comma-separated output paths")

    def load(name):
        return loads(sys.stdin.read() if name == "-" else Path(name).read_text(encoding="utf8"))

    options = vars(parser.parse_args())
    action = options.pop("action")
    fields = options.pop("fields",None)
    try:
        if action == "start":
            job = load(options.pop("input"))
            if not isinstance(job,dict) or set(job)-{"base","designs","scenarios","metrics",
                                                    "analysis","meshes","ranges","groups"}:
                raise ValueError("provide frontier inputs without selection or storage options")
            output = advance(**options,**job)
        else:
            if options.get("metrics"):
                options["metrics"] = load(options["metrics"])
            output = {"merge":merge,"resume":resume,"page":page,"screen":screen,"recover":recover,"paired":paired}[action](**options)
        if fields:
            output = {key:read(output,key) for key in fields.split(",")}
        print(_dump(output))
    except (ValueError,TypeError,KeyError,IndexError,ArithmeticError,RuntimeError,OSError,
            AttributeError,sqlite3.Error) as exc:
        print(_dump(dict(action=action,error=str(exc))),file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

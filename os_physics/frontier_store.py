"""Transactional, single-writer storage for indexed design studies."""
from contextlib import closing
from hashlib import sha256
from heapq import merge as merge_sorted
from itertools import groupby
import json
from pathlib import Path
import sqlite3
from time import monotonic, perf_counter_ns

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
    if data["format"] not in ("os-physics/frontier-1","os-physics/frontier-2","os-physics/frontier-3") or not 0 <= count <= data["total"]:
        raise ValueError("invalid frontier journal")
    if (data["format"] == "os-physics/frontier-3") != bool(data.get("capture")):
        raise ValueError("invalid field capture header")
    return data, key, count


class _Clock:
    """Per-invocation soft limit, independent of journal identity."""

    def __init__(self, seconds):
        import math
        if seconds is not None and (type(seconds) not in (int,float)
                                    or not math.isfinite(seconds) or seconds < 0):
            raise ValueError("time_budget_s must be finite and nonnegative")
        self.limit = seconds
        self.start = monotonic()

    def expired(self):
        return self.limit is not None and monotonic()-self.start >= self.limit

    def report(self, **result):
        if self.limit is not None:
            elapsed = monotonic()-self.start
            result.update(elapsed_s=elapsed,time_budget_s=self.limit,
                          overrun_s=max(0.,elapsed-self.limit))
        return result


def _validate_intervals(grid,budget):
    if budget is None:
        return
    if type(budget) is not int or budget < 0 or not (
            grid.analysis in ("thermal_loop","solid_loop") or
            grid.analysis is None and grid.base.get("kind") == "thermal"
            and grid.base.get("times_s") is not None):
        raise ValueError("interval_budget needs transient thermal, thermal_loop or solid_loop and a nonnegative integer")


def advance(path, *, source, revision, resume=False, budget=None, time_budget_s=None,
            shard=None, interleave=False, capture=None, interval_budget=None, **job):
    """Commit at most budget additional evaluations, including failed solves."""
    if not all(isinstance(s,str) and s.strip() for s in (source,revision)):
        raise ValueError("provide source and revision")
    if budget is not None and (type(budget) is not int or budget < 0):
        raise ValueError("budget counts additional evaluations")
    clock = _Clock(time_budget_s)
    grid = _Grid(**job)
    _validate_intervals(grid,interval_budget)
    start, end = 0, grid.size
    extra = {}
    if capture is not None:
        if (not isinstance(capture,dict) or not capture
                or any(not isinstance(k,str) or not k or type(v) is not int or v<1
                       for k,v in capture.items())):
            raise ValueError("use capture with field paths and positive chunk lengths")
        extra["capture"] = capture
    if interleave:
        if shard is not None:
            raise ValueError("interleave requires an unsharded target")
        extra["interleave"] = True
    if shard is not None:
        start,end = shard
        if type(start) is not int or type(end) is not int or not 0 <= start < end <= grid.size:
            raise ValueError("give a nonempty half-open shard within the study")
        extra["shard"] = [start,end]
    version = 3 if capture else 2 if interleave else 1
    raw = _dump(dict(format=f"os-physics/frontier-{version}", source=source, revision=revision,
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
                if interleave:
                    db.execute("CREATE TABLE cursor (step INTEGER)")
                    db.execute("INSERT INTO cursor VALUES (0)")
                    db.execute("CREATE TABLE arrival (pos INTEGER PRIMARY KEY, idx INTEGER UNIQUE)")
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
        order = _pending(db,grid) if interleave else enumerate(range(count,stop))
        checkpoint = _checkpoint(db)
        for i in range(count,stop):
            if checkpoint and interleave:
                # An adaptive proposal may lie ahead of the sequential cursor.
                step,slot = None,checkpoint[0]
                grid.point(slot)
            else:
                step,slot = next(order)
            if clock.expired():
                stop = i
                extra["stopped"] = "time_budget_s"
                break
            j = start+slot
            if interval_budget == 0:
                stop = i
                extra.update(stopped="interval_budget",pending_index=j)
                break
            if checkpoint or interval_budget is not None:
                if checkpoint and checkpoint != (j,):
                    raise ValueError("checkpoint does not match pending sample")
                steps = _LoopSteps(db,key,j)
                row, pages = _evaluate(grid,j,capture,steps,interval_budget,clock)
                if interval_budget is not None:
                    interval_budget -= steps.advanced
                if row is None:
                    stop = i
                    extra.update(stopped="interval_budget" if interval_budget == 0 else "time_budget_s",
                                 pending_index=j, intervals=steps.count-1, time_s=steps.time_s)
                    break
                checkpoint = None
            else:
                steps = None
                row, pages = _evaluate(grid,j,capture)
            with db:
                if steps is not None:
                    db.execute("DELETE FROM loop_steps")
                if interleave:
                    if step is not None:
                        db.execute("UPDATE cursor SET step=?", (step+1,))
                    db.execute("INSERT INTO arrival VALUES (?,?)",(i,slot))
                db.execute("INSERT INTO samples VALUES (?,?,?)",(slot,row,_digest(key+row)))
                _capture(db,key,row,pages)
                del pages
                db.execute("UPDATE study SET completed=?", (i+1,))
        return clock.report(completed=stop, added=stop-count, total=end-start, **extra)


def _pending(db,grid):
    # Resume from the earliest unfinished round. Reused shards can leave holes.
    stride = grid.size // len(grid.designs)
    start, = db.execute("SELECT step FROM cursor").fetchone()
    for step in range(start,grid.size):
        r,design = divmod(step,len(grid.designs))
        i = design*stride+r
        if not db.execute("SELECT 1 FROM samples WHERE idx=?",(i,)).fetchone():
            yield step,i


def reuse(path, parts, *, retry=False, keep_capture=False):
    """Seed a fresh interleaved run with compatible committed subsets."""
    import os
    from tempfile import TemporaryDirectory

    if not parts or isinstance(parts,(str,bytes)):
        raise ValueError("provide input journals")
    target = Path(path).resolve()
    with _open(parts[0]) as db:
        data,_,_ = _header(db)
    capture = data.get("capture") if keep_capture else None
    if keep_capture and not capture:
        raise ValueError("keep_capture requires captured fields on every input")
    grid = _Grid(**data["job"])
    count = skipped = 0
    with TemporaryDirectory(dir=target.parent) as root:
        tmp = Path(root)/"seed.sqlite"
        advance(tmp,source=data["source"],revision=data["revision"],interleave=True,
                budget=0,capture=capture,**data["job"])
        with _open(tmp,True) as out, out:
            base,dest,_ = _header(out)
            for part in parts:
                with _open(part) as db:
                    info,key,n = _header(db)
                    for name in ("source","revision","job","environment"):
                        if _dump(info.get(name)) != _dump(base[name]):
                            raise ValueError(f"journals differ in {name}")
                    if capture and info.get("capture") != capture:
                        raise ValueError("journals differ in capture")
                    start,end = info.get("shard",[0,grid.size])
                    if not 0 <= start < end <= grid.size or end-start != info["total"]:
                        raise ValueError("invalid study interval")
                    for pos,row in enumerate(_rows(db,key,0,n,arrival=info.get("interleave"))):
                        i = row["index"]
                        if (not start <= i < end or (not info.get("interleave") and i != start+pos)
                                or row["select"] != grid.point(i)["select"]):
                            raise ValueError("misaligned sample")
                        if retry and ("error" in row["result"] or row["result"].get("missing")):
                            skipped += 1
                            continue
                        raw = _dump(row)
                        old = out.execute("SELECT result FROM samples WHERE idx=?",(i,)).fetchone()
                        if old and old[0] != raw:
                            raise ValueError(f"conflicting results at {i}")
                        if capture and "error" not in row["result"]:
                            for field,chunk in capture.items():
                                _copy_capture(db,out,i,field,chunk,key+raw,dest+raw,
                                              compare=bool(old))
                        if old:
                            continue
                        out.execute("INSERT INTO samples VALUES (?,?,?)",(i,raw,_digest(dest+raw)))
                        out.execute("INSERT INTO arrival VALUES (?,?)",(count,i))
                        count += 1
            out.execute("UPDATE study SET completed=?", (count,))
        os.link(tmp,target)
    return dict(completed=count,total=grid.size,skipped_records=skipped)


def _rows(db, key, start, end, *, sparse=False, arrival=False):
    query = ("SELECT pos,result,digest,s.idx FROM arrival JOIN samples s USING(idx) "
             "WHERE pos>=? AND pos<? ORDER BY pos" if arrival else
             "SELECT idx,result,digest,idx FROM samples WHERE idx>=? AND idx<? ORDER BY idx")
    expected = start
    for pos,raw,digest,idx in db.execute(query,(start,end)):
        if (not sparse and pos != expected) or _digest(key+raw) != digest:
            raise ValueError(f"missing sample or checksum mismatch at {expected}")
        row = json.loads(raw)
        if arrival and idx != row["index"]:
            raise ValueError("misaligned arrival")
        expected = pos+1
        yield row
    if not sparse and expected < end:
        raise ValueError(f"missing sample or checksum mismatch at {expected}")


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
                    total=data["total"], next=end, rows=list(_rows(db,key,start,end,arrival=data.get("interleave"))))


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
        advance(tmp,source=data["source"],revision=data["revision"],budget=0,
                capture=data.get("capture"),**data["job"])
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
                        if "error" not in row["result"]:
                            for field,chunk in data.get("capture",{}).items():
                                _copy_capture(db,out,i,field,chunk,key+raw,dest+raw)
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


def recover(path, index, *, revision, cache=False):
    """Recompute one committed witness from its stored inputs and declared revision."""
    if type(index) is not int or index < 0:
        raise ValueError("give a nonnegative index")
    with _open(path) as db:
        data,key,count = _header(db)
        if "shard" in data or (index >= count and not data.get("interleave")) or revision != data["revision"]:
            raise ValueError("select a committed sample with matching revision")
        if "environment" in data and data["environment"] != _environment():
            raise ValueError("solver environment changed")
        saved = next(_rows(db,key,index,index+1))
        grid = _Grid(**data["job"])
        case = grid.inputs(grid.point(index))
        if cache and db.execute("SELECT 1 FROM sqlite_master WHERE type='table' "
                                "AND name='field_cache'").fetchone():
            entry = db.execute("SELECT payload,digest FROM field_cache WHERE idx=?",(index,)).fetchone()
            if entry:
                payload,digest = entry
                if _digest(key+_dump(saved)+payload) != digest:
                    raise ValueError("cached field checksum mismatch")
                record = json.loads(payload)
                if grid.summary(grid.point(index),case,record["fields"]) != saved["result"]:
                    raise ValueError("cached summary changed")
                return dict(saved=saved,source=data["source"],revision=revision,inputs=case,
                            environment=data.get("environment"),summary_verified=True,
                            analysis=grid.analysis,cache_hit=True,**record)
    from .project import run
    fields = run(case,grid.analysis)
    summary = grid.summary(grid.point(index),case,fields)
    if summary != saved["result"]:
        raise ValueError(f"recomputed summary changed at {index}")
    extra = {}
    if cache:
        from .project import _environment as runtime
        extra.update(cache_hit=False,field_runtime=runtime())
        payload = _dump(dict(fields=fields,field_runtime=extra["field_runtime"]))
        with _open(path,True) as db, db:
            db.execute("BEGIN IMMEDIATE")
            if _header(db)[1] != key or next(_rows(db,key,index,index+1)) != saved:
                raise ValueError("journal changed during recovery")
            db.execute("CREATE TABLE IF NOT EXISTS field_cache "
                       "(idx INTEGER PRIMARY KEY, payload TEXT, digest TEXT)")
            db.execute("INSERT INTO field_cache VALUES (?,?,?)",
                       (index,payload,_digest(key+_dump(saved)+payload)))
    return dict(saved=saved,source=data["source"],revision=revision,inputs=case,**extra,
                environment=data.get("environment"), summary_verified=True,
                analysis=grid.analysis,fields=fields)


def partition(path, index, field, *, revision, chunk=256):
    """Index one list from a verified recovery. Publish all chunks atomically."""
    from .study import read
    if type(chunk) is not int or chunk < 1:
        raise ValueError("give a positive chunk length")
    with _open(path) as db:
        if field in _header(db)[0].get("capture",{}):
            raise ValueError("use slice for fields captured at solve time")
    record = recover(path,index,revision=revision,cache=True)
    values = read(record["fields"],field)
    if not isinstance(values,list):
        raise ValueError("select a list under fields")
    meta = dict(index=index,field=field,total=len(values),chunk=chunk,
                field_runtime=record["field_runtime"])
    with _open(path,True) as db, db:
        db.execute("BEGIN IMMEDIATE")
        data,key,_ = _header(db)
        saved = next(_rows(db,key,index,index+1))
        if saved != record["saved"] or data["revision"] != revision:
            raise ValueError("journal changed during partition")
        digest, = db.execute("SELECT digest FROM field_cache WHERE idx=?", (index,)).fetchone()
        _write_pages(db,key+_dump(saved)+digest,meta,values)
    return meta


def _checkpoint(db):
    if db.execute("SELECT 1 FROM sqlite_master WHERE name='loop_steps'").fetchone():
        return db.execute("SELECT sample FROM loop_steps LIMIT 1").fetchone()


class _LoopSteps:
    """One pending global sample. Each committed row contains an entire endpoint."""

    def __init__(self,db,key,index):
        self.db, self.index = db,index
        self.prefix = key + f"/loop/{index}/"
        self.rows = []
        self.advanced = 0
        self.started = perf_counter_ns()
        self.previous_ns = 0
        db.execute("CREATE TABLE IF NOT EXISTS loop_steps "
                   "(pos INTEGER PRIMARY KEY, sample INTEGER, payload TEXT, digest TEXT)")
        for pos,sample,raw,digest in db.execute("SELECT * FROM loop_steps ORDER BY pos"):
            if (sample != index or pos != self.count or
                    digest != _digest(self.prefix+str(pos)+raw)):
                raise ValueError("invalid thermal loop checkpoint")
            self.rows.append(json.loads(raw))
            self.previous_ns = self.rows[-1].get("evaluation_ns",0)

    @property
    def count(self):
        return len(self.rows)

    @property
    def time_s(self):
        return self.rows[-1]["time_s"]

    def read(self,i):
        return self.rows[i]

    def append(self,row):
        # Commit the final ordinary thermal endpoint only with its summary.
        # If interrupted there, regenerate instantaneous rates in the last step.
        if row.get("final"):
            self.advanced += 1
            return
        raw = _dump(dict(row,evaluation_ns=self.previous_ns+perf_counter_ns()-self.started))
        with self.db:
            self.db.execute("INSERT INTO loop_steps VALUES (?,?,?,?)",
                            (self.count,self.index,raw,_digest(self.prefix+str(self.count)+raw)))
        # The solver mutates cumulative totals after each append.
        self.advanced += int(self.count > 0)
        self.rows.append(json.loads(raw))

    def solve(self,analysis,case,budget,clock):
        from inspect import signature
        if analysis is None:
            from . import thermal
            job = case.copy()
            metadata = job.pop("metadata",{})
            if job.pop("kind") != "thermal" or job.get("times_s") is None:
                raise ValueError("checkpoint requires a transient thermal case")
            signature(thermal.solve).bind(**job)
            result = thermal._solve(**job,_journal=self,_budget=budget,_timer=clock,_batch=True)
            if result.get("complete") is False:
                return None
            return dict(result,kind="thermal",metadata=metadata)
        if analysis == "solid_loop":
            from .solid_loop import solve, _solve
        else:
            from .lens_cooling import thermal_loop as solve, _loop as _solve
        signature(solve).bind(**case)
        state = _solve(**case,journal=self,budget=budget,timer=clock)
        if state.get("complete") is False:
            return None
        return json.loads(_dump(state))

    def materialize(self):
        return ([r["temperature_K"] for r in self.rows],
                [r["step"] for r in self.rows[1:]])


def _evaluate(grid,index,capture,steps=None,budget=None,clock=None):
    from .study import read
    pages = []
    def select(fields):
        for field,chunk in capture.items():
            values = read(fields,field)
            if not isinstance(values,list):
                raise ValueError(f"capture expects a list at {field}")
            pages.append((field,chunk,values))
    if steps is None:
        result = grid.evaluate(index,capture=select) if capture else grid.evaluate(index)
    else:
        point = grid.point(index)
        case = grid.inputs(point)
        try:
            fields = steps.solve(grid.analysis,case,budget,clock)
        except (KeyError, IndexError, TypeError, ValueError, RuntimeError, ArithmeticError) as exc:
            result = dict(point if grid.expanded else {},error=str(exc),error_type=type(exc).__name__)
        else:
            if fields is None:
                return None,None
            if capture:
                select(fields)
            result = grid.summary(point,case,fields)
    return _dump(dict(index=index,**grid.point(index),result=result)), pages


def _capture(db,key,row,pages):
    if not pages:
        return
    from .project import _environment
    runtime = _environment()
    index = json.loads(row)["index"]
    for field,chunk,values in pages:
        meta = dict(index=index,field=field,total=len(values),chunk=chunk,
                    field_runtime=runtime,captured=True)
        _write_pages(db,key+row+"capture",meta,values)


def _write_meta(db,prefix,meta):
    index,field = meta["index"],meta["field"]
    raw = _dump(meta)
    signature = _digest(prefix+raw)
    db.execute("CREATE TABLE IF NOT EXISTS field_pages "
               "(idx INTEGER, field TEXT, start INTEGER, payload TEXT, digest TEXT,"
               "PRIMARY KEY(idx,field,start))")
    db.execute("INSERT INTO field_pages VALUES (?,?,?,?,?)",(index,field,-1,raw,signature))
    return signature


def _write_pages(db,prefix,meta,values):
    signature = _write_meta(db,prefix,meta)
    index,field,chunk = meta["index"],meta["field"],meta["chunk"]
    for start in range(0,len(values),chunk):
        raw = _dump(values[start:start+chunk])
        db.execute("INSERT INTO field_pages VALUES (?,?,?,?,?)",
                   (index,field,start,raw,_digest(signature+str(start)+raw)))


def _entry(db,index,field,offset):
    row = db.execute("SELECT payload,digest FROM field_pages "
                     "WHERE idx=? AND field=? AND start=?",(index,field,offset)).fetchone()
    if not row:
        raise ValueError("missing field partition or chunk")
    return row


def _checked_chunk(db,index,field,offset,signature):
    raw,check = _entry(db,index,field,offset)
    if _digest(signature+str(offset)+raw) != check:
        raise ValueError("field chunk checksum mismatch")
    return raw


def _copy_capture(db,out,index,field,chunk,source,dest,*,compare=False):
    raw,signature = _entry(db,index,field,-1)
    if _digest(source+"capture"+raw) != signature:
        raise ValueError("partition checksum mismatch")
    meta = json.loads(raw)
    if (meta["index"] != index or meta["field"] != field or meta["chunk"] != chunk
            or not meta["captured"] or meta["total"] < 0):
        raise ValueError("invalid captured partition")
    if compare:
        original,new = _entry(out,index,field,-1)
        if original != raw:
            raise ValueError(f"conflicting field metadata at {index}/{field}")
    else:
        new = _write_meta(out,dest+"capture",meta)
    for offset in range(0,meta["total"],chunk):
        raw = _checked_chunk(db,index,field,offset,signature)
        if compare:
            if _checked_chunk(out,index,field,offset,new) != raw:
                raise ValueError(f"conflicting field values at {index}/{field}/{offset}")
            continue
        out.execute("INSERT INTO field_pages VALUES (?,?,?,?,?)",
                    (index,field,offset,raw,_digest(new+str(offset)+raw)))


def _field_meta(db,data,key,saved,index,field):
    raw,signature = _entry(db,index,field,-1)
    if field in data.get("capture",{}):
        token = "capture"
    else:
        digest = db.execute("SELECT digest FROM field_cache WHERE idx=?", (index,)).fetchone()
        token = digest[0] if digest else None
    if not token or _digest(key+_dump(saved)+token+raw) != signature:
        raise ValueError("partition checksum mismatch")
    meta = json.loads(raw)
    if meta["index"] != index or meta["field"] != field or meta["total"] < 0 or meta["chunk"] < 1:
        raise ValueError("invalid field cursor or partition")
    return meta,signature


def slice_field(path, index, field, *, start=0, limit=100):
    """Read archived data without solving, loading the full cache or requiring its runtime."""
    if (type(index) is not int or index < 0 or type(start) is not int or start < 0
            or type(limit) is not int or limit < 1):
        raise ValueError("give nonnegative index and start and positive limit")
    with _open(path) as db:
        data,key,_ = _header(db)
        first,last = data.get("shard",[0,data["total"]])
        if not first <= index < last:
            raise ValueError("index outside journal")
        saved = next(_rows(db,key,index-first,index-first+1))
        if saved["index"] != index:
            raise ValueError("misaligned field index")
        if "error" in saved["result"] and field in data.get("capture",{}):
            raise ValueError("no captured field for failed solve")
        meta,signature = _field_meta(db,data,key,saved,index,field)
        if start > meta["total"]:
            raise ValueError("invalid field cursor or partition")
        chunk = meta["chunk"]
        end = min(meta["total"],start+limit)
        rows = []
        for offset in range(start-start%chunk,end if end>start else 0,chunk):
            raw = _checked_chunk(db,index,field,offset,signature)
            rows.extend(json.loads(raw)[max(start-offset,0):end-offset])
        return dict(**meta,source=data["source"],revision=data["revision"],
                    environment=data.get("environment"),start=start,next=end,rows=rows)


def recheck(path, index, *, revision, field=None):
    """Compare a fresh solve in another runtime without updating the journal."""
    from .project import _environment as runtime
    from .study import read

    if type(index) is not int or index < 0 or not revision.strip():
        raise ValueError("give a global index and current solver revision")
    with _open(path) as db:
        data,key,_ = _header(db)
        if "shard" in data:
            raise ValueError("merge shards before rechecking")
        saved = next(_rows(db,key,index,index+1))
    grid = _Grid(**data["job"])
    point = grid.point(index)
    if any(saved[k] != v for k,v in point.items()):
        raise ValueError("archived selection no longer resolves to the same parameters")
    result = grid.solve(index)
    current = grid.summary(point,result["inputs"],result["fields"])
    original = saved["result"]
    deltas = {}
    for name,spec in grid.metrics.items():
        a = original.get("values",{}).get(name)
        b = current["values"][name]
        deltas[name] = dict(unit=spec["unit"],change=None if a is None or b is None else b-a)
    report = dict(saved=saved,current=current,source=data["source"],changes=deltas,
                  summary_equal=current==original,original_revision=data["revision"],
                  revision=revision,original_environment=data.get("environment"),runtime=runtime())
    if field is None:
        return report
    return dict(report,comparison=_compare_field(path,index,field,read(result["fields"],field)))


def _compare_field(path,index,field,values):
    import numpy as np
    page_data = slice_field(path,index,field)
    if not isinstance(values,list) or len(values)!=page_data["total"]:
        raise ValueError("field length changed")
    comparison = dict(field=field,total=len(values),peak=None,
                      original_runtime=page_data["field_runtime"])
    while page_data["rows"]:
        start,end = page_data["start"],page_data["next"]
        a,b = np.asarray(page_data["rows"]),np.asarray(values[start:end])
        if (a.shape != b.shape or a.dtype.kind not in "fiu" or b.dtype.kind not in "fiu"
                or not np.isfinite(a).all() or not np.isfinite(b).all()):
            raise ValueError("compare matching rectangular finite numeric arrays")
        if a.size:
            delta = np.abs(b.astype(float)-a.astype(float))
            idx = np.unravel_index(np.argmax(delta),delta.shape)
            peak = comparison["peak"]
            if peak is None or delta[idx] > peak["absolute"]:
                comparison["peak"] = dict(indices=[start+int(idx[0]),*map(int,idx[1:])],
                                          original=a[idx].item(),current=b[idx].item(),
                                          absolute=float(delta[idx]))
        if end == len(values):
            break
        page_data = slice_field(path,index,field,start=end)
    return comparison


def review(path, parts, *, indices, revision, field, time_budget_s=None):
    """Solve selected global indices once each and compare every archived copy."""
    from .project import _environment as runtime
    from .study import read

    clock = _Clock(time_budget_s)
    if (not isinstance(indices,list) or not indices or any(type(i) is not int for i in indices)
            or len(set(indices)) != len(indices) or not revision.strip()):
        raise ValueError("provide distinct global indices and current revision")
    if (not isinstance(field,list) or not field or any(not isinstance(f,str) or not f for f in field)
            or len(set(field)) != len(field)):
        raise ValueError("give distinct field paths")
    archives = [path,*parts]
    origins = []
    for part in archives:
        with _open(part) as db:
            info,key,count = _header(db)
        if not origins:
            job = info["job"]
            grid = _Grid(**job)
            if any(not 0 <= i < grid.size for i in indices):
                raise ValueError("index outside study")
        elif _dump(info["job"]) != _dump(job) or info["source"] != origins[0]["source"]:
            raise ValueError("different study inputs or source")
        start,end = info.get("shard",[0,grid.size])
        if not 0 <= start < end <= grid.size or end-start != info["total"]:
            raise ValueError("invalid shard bounds")
        origins.append(dict(source=info["source"],revision=info["revision"],
                            environment=info.get("environment"),digest=key,
                            start=start,end=end,completed=count,interleave=info.get("interleave",False)))

    rows = []
    for i in indices:
        if clock.expired():
            break
        point = grid.point(i)
        copies = []
        for j,(part,meta) in enumerate(zip(archives,origins)):
            slot = i-meta["start"]
            if not meta["start"] <= i < meta["end"]:
                continue
            if not meta["interleave"] and slot >= meta["completed"]:
                continue
            with _open(part) as db:
                saved = next(_rows(db,meta["digest"],slot,slot+1,sparse=meta["interleave"]),None)
            if saved is None:
                continue
            if saved["index"] != i or any(saved[k] != v for k,v in point.items()):
                raise ValueError("misaligned archived sample")
            copies.append(dict(archive=j,saved=saved["result"]))
        row = dict(index=i,copies=copies)
        rows.append(row)
        if not copies:
            row["status"] = "unavailable"
            continue
        def compare(fields):
            for copy in copies:
                if "error" not in copy["saved"]:
                    part = archives[copy["archive"]]
                    copy["comparisons"] = [_compare_field(part,i,f,read(fields,f)) for f in field]

        current = grid.evaluate(i,capture=compare)
        row.update(current=current,status="error" if "error" in current else "solved")
        for copy in copies:
            copy["summary_equal"] = current == copy["saved"]
    return clock.report(archives=origins,revision=revision,runtime=runtime(),rows=rows,
                        pending=indices[len(rows):])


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
            if any(spec.get(k) != old.get(k) for k in ("path","unit","reduce","require_true")):
                raise ValueError("keep stored metric names, paths and units, reductions and guards")
        grid = _Grid(**dict(job,metrics=metrics))
        reports = {}
        offset = seen = 0
        width = grid.width // len(grid.meshes)
        for design in grid.designs:
            worst, witnesses = {}, {}
            counts = dict(combinations=0,violated=0,mesh_disagreement=0,incomplete=0)
            remaining = grid.width*len(grid.scenarios)
            for scenario in grid.scenarios:
                # Synchronized cursors compare the same parameters on every mesh.
                streams = [_rows(db,key,i,i+width,sparse=True)
                           for i in range(offset,offset+grid.width,width)]
                offset += grid.width
                def parameter(item):
                    return item["index"] % width
                for _,peers in groupby(merge_sorted(*streams,key=parameter),parameter):
                    group = list(peers)
                    seen += len(group)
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
                    if bad and len(group) < len(grid.meshes):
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
        if seen != count:
            raise ValueError("missing sample or checksum mismatch")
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


def _proposal(db,key,grid,strategy):
    """Choose one parameter level. Keep all designs and mesh peers together."""
    from fractions import Fraction
    from itertools import product
    from math import prod

    sizes = [v[2] for v in grid.ranges.values()]
    if not sizes:
        raise ValueError("adaptive sampling requires ranges")
    peers = grid.size//prod(sizes)
    costs = {}
    if strategy == "rate":
        db.execute("CREATE TABLE IF NOT EXISTS timings "
                   "(idx INTEGER PRIMARY KEY, ns INTEGER, digest TEXT)")
        for i,ns,digest in db.execute("SELECT * FROM timings"):
            if type(ns) is not int or ns < 1 or digest != _digest(f"{key}/{i}/{ns}"):
                raise ValueError("invalid evaluation timing")
            costs[i] = ns
    measured = {}
    levels = {}
    stop = 3+len(sizes)
    for row in _rows(db,key,0,grid.size,sparse=True):
        keys = row["select"]
        if row["index"] in costs:
            measured.setdefault(tuple(keys[3:stop]),[]).append(costs[row["index"]])
        peer = tuple(keys[:3]+keys[stop:])
        levels.setdefault(tuple(keys[3:stop]),{})[peer] = row["result"].get("values",{})
    for k in sorted(levels):
        if len(levels[k]) != peers:
            return k,"complete_peers",peers-len(levels[k]),None
    if strategy == "corners":
        for k in product(*[(0,n-1) for n in sizes]):
            if k not in levels:
                return k,"endpoint",peers,None
    else:
        center = tuple((n-1)//2 for n in sizes)
        if center not in levels:
            return center,"center",peers,None
        for axis,n in enumerate(sizes):
            for endpoint in (0,n-1):
                k = center[:axis]+(endpoint,)+center[axis+1:]
                if k not in levels:
                    return k,"axial",peers,None

    def crosses(left,right):
        for peer,values in levels[left].items():
            for name,spec in grid.metrics.items():
                a,b = values.get(name),levels[right][peer].get(name)
                if a is None or b is None:
                    continue
                if ("max" in spec and (a > spec["max"]) != (b > spec["max"])
                        or "min" in spec and (a < spec["min"]) != (b < spec["min"])):
                    return True
        return False

    def disagreements(point):
        # Compare the same bound at fixed design, scenario and property labels.
        statuses = {}
        for peer,values in levels[point].items():
            for name,spec in grid.metrics.items():
                value = values.get(name)
                if value is None:
                    continue
                for bound in ("min","max"):
                    if bound in spec:
                        bad = value < spec[bound] if bound == "min" else value > spec[bound]
                        tag = (peer[:2]+peer[3:],name,bound)
                        statuses.setdefault(tag,[]).append(bad)
        return {tag:len(set(states))==2 for tag,states in statuses.items()
                if strategy == "mesh" or len(states)==len(grid.axes[2])}

    splits = {p:disagreements(p) for p in levels} if strategy in ("mesh","gain","rate") else {}
    if strategy == "mesh":
        splits = {p:{t for t,v in tags.items() if v} for p,tags in splits.items()}
    best = None
    for axis,n in enumerate(sizes):
        lines = {}
        for point in levels:
            lines.setdefault(point[:axis]+point[axis+1:],[]).append(point)
        for points in lines.values():
            points.sort()
            # A newly bisected edge seeds transverse lines, often with
            # neither endpoint present. Keep these reachable until full.
            for edge in (0,n-1):
                point = points[0]
                k = point[:axis]+(edge,)+point[axis+1:]
                if k not in levels:
                    candidate = (0,1,0,tuple(-v for v in k),k)
                    if best is None or candidate > best:
                        best = candidate
            for left,right in zip(points,points[1:]):
                gap = right[axis]-left[axis]
                if gap < 2:
                    continue
                k = left[:axis]+(left[axis]+gap//2,)+left[axis+1:]
                score = 0
                if strategy in ("gain","rate"):
                    a,b = splits[left],splits[right]
                    changed = sum(a[tag]!=b[tag] for tag in a.keys() & b.keys())
                    score = Fraction(changed*(gap-1),peers)
                    if strategy == "rate" and changed:
                        samples = measured.get(left,[]) + measured.get(right,[])
                        if not samples:
                            samples = list(costs.values())
                        if not samples:
                            raise ValueError("rate needs measured costs, start refinement on a fresh journal")
                        score *= Fraction(10**9*len(samples),sum(samples))
                    rank = 4 if changed else 0
                elif splits and splits[left] != splits[right]:
                    rank = 4
                elif splits and splits[left]:
                    rank = 3
                else:
                    rank = 2 if crosses(left,right) else 0
                candidate = (score,rank,Fraction(gap,n-1),
                             tuple(-v for v in k),k)
                if best is None or candidate > best:
                    best = candidate
    if best is None:
        raise ValueError("missing indices in adaptive journal")
    if strategy != "corners" and best[1] < 2:
        # Cover interactions away from the central lines. Always include
        # a reachable unsampled grid point even when the pool is exhausted.
        import random
        rng = random.Random(len(levels))
        pool = {tuple(rng.randrange(n) for n in sizes) for _ in range(64)}
        pool.add(best[-1])
        def separation(candidate):
            nearest = min(sum(((a-b)/(n-1))**2 for a,b,n in zip(candidate,p,sizes))
                          for p in levels)
            return nearest,tuple(-v for v in candidate)
        return max(pool-levels.keys(),key=separation),"spread",peers,0
    return best[-1],("widest","endpoint","limit_crossing","mesh_split","mesh_boundary")[best[1]],peers,float(best[0])


def refine(path, *, revision, budget, interval_budget=None, time_budget_s=None, strategy="corners", min_gain=None, whole_levels=False):
    """Bisect finite grid lines, prioritizing sampled changes of limit status."""
    from itertools import product
    if type(budget) is not int or budget < 1:
        raise ValueError("give a positive sample budget")
    if strategy not in ("corners", "star", "mesh", "gain", "rate"):
        raise ValueError("choose corners, star, mesh, gain or rate strategy")
    import math
    if min_gain is not None and (strategy not in ("gain","rate") or type(min_gain) not in (int,float)
                                 or not math.isfinite(min_gain) or min_gain < 0):
        raise ValueError("min_gain requires gain or rate strategy and a finite nonnegative threshold")
    if type(whole_levels) is not bool:
        raise ValueError("whole_levels requires a boolean")
    clock = _Clock(time_budget_s)
    proposals = []
    with _open(path,True) as db:
        data,key,count = _header(db)
        if not data.get("interleave") or revision != data["revision"]:
            raise ValueError("use an interleaved journal with matching revision")
        if data.get("environment") != _environment():
            raise ValueError("solver environment changed")
        checkpoint = _checkpoint(db)
        grid = _Grid(**data["job"])
        _validate_intervals(grid,interval_budget)
        if checkpoint and not grid.ranges:
            raise ValueError("resume pending thermal sample before refining without ranges")
        end = min(grid.size,count+budget)
        while count < end:
            if clock.expired():
                return clock.report(completed=count,total=grid.size,proposals=proposals,
                                    stopped="time_budget_s")
            if checkpoint:
                point = grid.point(checkpoint[0])
                k = tuple(point["select"][3:3+len(grid.ranges)])
                reason,cost,gain = "resume",1,None
            else:
                k,reason,cost,gain = _proposal(db,key,grid,strategy)
            item = dict(level=k[0] if len(k)==1 else list(k),reason=reason,added=0)
            if strategy == "gain":
                item.update(gain=gain)
            elif strategy == "rate":
                item.update(gain_per_s=gain,evaluation_s=0.)
            if min_gain is not None and gain is not None and gain < min_gain:
                return clock.report(completed=count,total=grid.size,proposals=proposals,
                            stopped="min_gain",pending=item,needed=cost)
            if whole_levels and cost > end-count:
                return clock.report(completed=count,total=grid.size,proposals=proposals,
                            stopped="budget",pending=item,needed=cost)
            proposals.append(item)
            axes = grid.axes.copy()
            axes[3:3+len(k)] = [[v] for v in k]
            candidates = checkpoint or map(grid.index,product(*axes))
            for i in candidates:
                if db.execute("SELECT 1 FROM samples WHERE idx=?",(i,)).fetchone():
                    continue
                if (not whole_levels or not item["added"]) and clock.expired():
                    if not item["added"]:
                        proposals.pop()
                    return clock.report(completed=count,total=grid.size,proposals=proposals,
                                        stopped="time_budget_s",pending=item,needed=cost-item["added"])
                started = perf_counter_ns()
                steps = None
                if interval_budget == 0:
                    return clock.report(completed=count,total=grid.size,proposals=proposals,
                                        stopped="interval_budget",pending_index=i)
                if checkpoint or interval_budget is not None:
                    steps = _LoopSteps(db,key,i)
                    raw,pages = _evaluate(grid,i,data.get("capture"),steps,interval_budget,clock)
                    if interval_budget is not None:
                        interval_budget -= steps.advanced
                    if raw is None:
                        return clock.report(completed=count,total=grid.size,proposals=proposals,
                            stopped="interval_budget" if interval_budget == 0 else "time_budget_s",
                            pending_index=i,intervals=steps.count-1,time_s=steps.time_s)
                    started -= steps.previous_ns
                    checkpoint = None
                else:
                    raw, pages = _evaluate(grid,i,data.get("capture"))
                ns = max(1,perf_counter_ns()-started)
                with db:
                    if steps is not None:
                        db.execute("DELETE FROM loop_steps")
                    db.execute("CREATE TABLE IF NOT EXISTS timings "
                               "(idx INTEGER PRIMARY KEY, ns INTEGER, digest TEXT)")
                    db.execute("INSERT INTO timings VALUES (?,?,?)",(i,ns,_digest(f"{key}/{i}/{ns}")))
                    if strategy == "rate":
                        item["evaluation_s"] += ns/1e9
                    db.execute("INSERT INTO samples VALUES (?,?,?)",(i,raw,_digest(key+raw)))
                    db.execute("INSERT INTO arrival VALUES (?,?)",(count,i))
                    _capture(db,key,raw,pages)
                    del pages
                    db.execute("UPDATE study SET completed=?", (count+1,))
                count += 1
                proposals[-1]["added"] += 1
                if count == end:
                    break
    return clock.report(completed=count,total=grid.size,proposals=proposals)


def resume(path, *, revision, budget=None, time_budget_s=None, interval_budget=None):
    """Use the committed study description to continue without resupplying inputs."""
    with _open(path) as db:
        data,_,_ = _header(db)
    return advance(path,source=data["source"],revision=revision,
                   resume=True,budget=budget,time_budget_s=time_budget_s,interval_budget=interval_budget,
                   capture=data.get("capture"),shard=data.get("shard"),interleave=data.get("interleave",False),**data["job"])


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
    for action in ("review","refine","recheck","partition","slice","reuse","merge","start","resume","page","screen","recover","paired"):
        command = commands.add_parser(action)
        command.add_argument("path",help="local SQLite study")
        if action == "start":
            command.add_argument("--interleave",action="store_true")
            command.add_argument("--capture",help="JSON file mapping field paths to chunk lengths")
            command.add_argument("--shard",nargs=2,type=int,metavar=("START","END"))
            command.add_argument("input",help="frontier JSON or - for stdin")
            command.add_argument("--source",required=True)
        if action in ("start","resume","recover","recheck","refine"):
            command.add_argument("--revision",required=True)
        if action in ("start","resume","refine"):
            command.add_argument("--interval-budget",type=int,help="limit new thermal intervals across samples")
        if action in ("start","resume","refine"):
            command.add_argument("--time-budget-s",type=float,
                                 help="soft wall time limit in seconds, checked between samples or whole levels")
            command.add_argument("--budget",type=int,required=action=="refine")
        if action == "refine":
            command.add_argument("--min-gain",type=float)
            command.add_argument("--whole-levels",action="store_true")
            command.add_argument("--strategy", choices=("corners", "star", "mesh", "gain", "rate"), default="corners")
        if action == "reuse":
            command.add_argument("--keep-capture",action="store_true",
                                 help="verify and retain matching captured field pages")
            command.add_argument("--retry",action="store_true")
        if action in ("merge","reuse","review"):
            command.add_argument("parts",nargs="+")
        if action == "paired":
            command.add_argument("reference")
        if action in ("partition","slice"):
            command.add_argument("index",type=int)
            command.add_argument("field")
        if action == "partition":
            command.add_argument("--revision",required=True)
            command.add_argument("--chunk",type=int,default=256)
        if action in ("page","slice"):
            command.add_argument("--start",type=int,default=0)
            command.add_argument("--limit",type=int,default=100)
        if action == "screen":
            command.add_argument("--provisional",action="store_true")
            command.add_argument("--metrics",help="replacement metrics JSON or - for stdin")
        if action == "review":
            command.add_argument("--indices",type=int,nargs="+",required=True)
            command.add_argument("--revision",required=True)
            command.add_argument("--field",action="append",required=True)
            command.add_argument("--time-budget-s",type=float)
        if action == "recheck":
            command.add_argument("index",type=int)
            command.add_argument("--field")
        if action == "recover":
            command.add_argument("index",type=int)
            command.add_argument("--cache",action="store_true")
        if action in ("review","recheck","partition","slice","page","screen","recover","paired"):
            command.add_argument("--fields",help="comma-separated output paths")

    def load(name):
        return loads(sys.stdin.read() if name == "-" else Path(name).read_text(encoding="utf8"))

    options = vars(parser.parse_args())
    action = options.pop("action")
    fields = options.pop("fields",None)
    try:
        if action == "start":
            if options.get("capture"):
                options["capture"] = load(options["capture"])
            job = load(options.pop("input"))
            if not isinstance(job,dict) or set(job)-{"base","designs","scenarios","metrics",
                                                    "analysis","meshes","ranges","groups"}:
                raise ValueError("provide frontier inputs without selection or storage options")
            output = advance(**options,**job)
        else:
            if options.get("metrics"):
                options["metrics"] = load(options["metrics"])
            output = {"review":review,"refine":refine,"recheck":recheck,"partition":partition,"slice":slice_field,"reuse":reuse,"merge":merge,"resume":resume,"page":page,"screen":screen,"recover":recover,"paired":paired}[action](**options)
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

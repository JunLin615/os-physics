"""Transactional, single-writer storage for indexed design studies."""
from contextlib import closing
from hashlib import sha256
import json
from pathlib import Path
import sqlite3

from .study import _Grid


def _dump(value):
    return json.dumps(value, allow_nan=False, separators=(",", ":"))


def _digest(raw):
    return sha256(raw.encode()).hexdigest()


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


def advance(path, *, source, revision, resume=False, budget=None, **job):
    """Commit at most budget additional evaluations, including failed solves."""
    if not all(isinstance(s,str) and s.strip() for s in (source,revision)):
        raise ValueError("provide source and revision")
    if budget is not None and (type(budget) is not int or budget < 0):
        raise ValueError("budget counts additional evaluations")
    grid = _Grid(**job)
    raw = _dump(dict(format="os-physics/frontier-1", source=source, revision=revision,
                     job=job, total=grid.size))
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
        _, saved, count = _header(db)
        if saved != key:
            raise ValueError("study, order, source or revision changed")
        stop = grid.size if budget is None else min(grid.size,count+budget)
        for i in range(count,stop):
            row = _dump(dict(index=i, **grid.point(i), result=grid.evaluate(i)))
            with db:
                db.execute("INSERT INTO samples VALUES (?,?,?)",(i,row,_digest(key+row)))
                db.execute("UPDATE study SET completed=?", (i+1,))
        return dict(completed=stop, added=stop-count, total=grid.size)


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
                    total=data["total"], next=end, rows=list(_rows(db,key,start,end)))


def report(path):
    """Verify and rank a complete study without solver calls."""
    with _open(path) as db:
        data, key, count = _header(db)
        if count != data["total"]:
            raise ValueError("incomplete study")
        grid = _Grid(**data["job"])
        return grid.report(r["result"] for r in _rows(db,key,0,count))

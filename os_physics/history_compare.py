"""Compare registered probes and conservative amounts across independent journals."""
import argparse
from contextlib import ExitStack
import json
import math
from pathlib import Path
import sqlite3

import numpy as np

from . import field_store, project, segment_store
from .study import read


def _number(x):
    if type(x) not in (int, float) or not math.isfinite(x):
        raise ValueError("expected a finite number")
    return float(x)


def _vector(y):
    if not isinstance(y, list):
        y = [y]
    if not y:
        raise ValueError("empty probe")
    if None in y:
        return None
    return np.array([_number(x) for x in y])


def _fields(path, key):
    count = sum(1 for _ in path.glob("step-*"))
    for i in range(count):
        step = path/f"step-{i:09d}"
        if not step.is_dir():
            raise ValueError("missing journal step")
        yield field_store._read_step(step, key)


def _steps(db, spec, key):
    for _, result in segment_store._pulses(db, spec, key):
        for row in result.get("history", result.get("steps")):
            yield dict(row, invalid=result.get("invalid_since_s") is not None,
                       jump=any(any(v) for v in row.get("projection_m", [])))


def _source(stack, path):
    path = Path(path)
    if path.is_dir():
        record = path/"case.json"
        spec = project.loads(record.read_text(encoding="utf8"))
        if spec["format"] != "os-physics/journal-1":
            raise ValueError("unknown field journal")
        key = field_store._digest(record)
        rows = _fields(path, key)
        model = spec["case"]
        analysis = model.get("analysis", model.get("kind", "field"))
        frame = spec["frame"]
        start = None
    elif path.suffix == ".jsonl":
        stream = stack.enter_context(path.open(encoding="utf8"))
        spec = project.loads(stream.readline())
        rows = (project.loads(line) for line in stream)
        model = {}
        key, analysis, frame = None, "jsonl", spec["frame"]
        start = spec.get("start_s")
    else:
        db = stack.enter_context(segment_store._open(path))
        db.execute("BEGIN")
        spec, key = segment_store._header(db)
        rows = _steps(db, spec, key)
        base = spec["base"]
        model = base.get("model", base)
        model = model.get("structure", model.get("geometry"))
        if spec["analysis"] == "hot_etalon":
            model = (base.get("spatial") or {}).get("backing",{}).get("structure")
            if model is None:
                raise ValueError("hot_etalon comparison needs a registered backing frame")
        frame = model["frame"]
        analysis = spec["analysis"]
        state = base.get("restart") or {}
        start = state.get("state", state).get("time_s", 0.)
    info = dict(source=spec["source"], revision=spec["revision"], frame=frame,
                analysis=analysis, journal_sha256=key)
    return rows, model, start, info, spec.get("fields", {})


def _lookup(row, path):
    try:
        return read(row, path)
    except ValueError:
        return None


def _probe(model, field, point_m, location, info):
    if point_m is None:
        if location is not None:
            raise ValueError("spatial sampling needs point_m")
        return lambda row: _vector(_lookup(row, field))
    p = _vector(point_m)
    if p is None or p.shape != (3,) or location not in ("nodes", "cells"):
        raise ValueError("give xyz point_m and nodes or cells")
    x = np.asarray(model["nodes_m"], dtype=float)
    hits = []
    for i, cell in enumerate(model["tetrahedra"]):
        a, b, c, d = x[cell]
        weights = np.linalg.solve(np.array([b-a,c-a,d-a]).T, p-a)
        w = np.r_[1-weights.sum(), weights]
        if min(w) >= -1e-12:
            hits.append((i, cell, w))
    if not hits or (location == "cells" and len(hits) != 1):
        raise ValueError("uncovered point or ambiguous cell trace")
    i, cell, w = hits[0]
    info.update(cell=i, nodes=cell, weights=w.tolist(), traces=len(hits))

    def sample(row):
        data = _lookup(row, field)
        if data is None:
            return None
        if location == "cells":
            return _vector(data[i])
        v = [_vector(data[j]) for j in cell]
        return None if any(y is None for y in v) else w @ np.stack(v)
    return sample


def _gate(bounds):
    a,b = map(_number, bounds)
    if b <= a:
        raise ValueError("empty gate")
    return dict(start_s=a, end_s=b, covered_s=0., integral=None, cursor=a, gap=False)


def _value(row, t):
    a,b,u,v = row
    f = (t-a)/(b-a)
    return (1-f)*u+f*v


def _integral(row, lo, hi):
    return (_value(row, lo)*.5+_value(row, hi)*.5)*(hi-lo)


def _add(total, x):
    if total is None:
        return x
    if total.shape != x.shape:
        raise ValueError("different vector dimensions")
    return total+x


def _segments(rows, sample, info, start, gates, kind, offset, mask, gap):
    last = None if start is None else _number(start)+offset
    prev = None
    info.update(samples=0, missing=0, excluded=0)
    for row in rows:
        t = _number(_number(row["time_s"])+offset)
        if last is not None and t <= last:
            raise ValueError("expected increasing clock")
        valid = _lookup(row, mask) if mask else True
        if type(valid) is not bool:
            raise ValueError("expected boolean mask")
        y = sample(row) if valid and not row.get("invalid") else None
        info["samples"] += 1
        info["missing"] += int(y is None)
        info.setdefault("first_s", t if last is None else last)
        info["last_s"] = t
        if y is not None:
            if info.setdefault("components", len(y)) != len(y):
                raise ValueError("variable probe dimension")
        if last is not None:
            dt = t-last
            if (y is None or (kind != "interval" and prev is None)
                    or row.get("jump") or (gap is not None and dt > gap)):
                info["excluded"] += 1
            else:
                if kind == "point":
                    piece = last,t,prev,y
                else:
                    rate = (y if kind == "interval" else y-prev)/dt
                    piece = last,t,rate,rate
                for g in gates:
                    lo,hi = max(last,g["start_s"]),min(t,g["end_s"])
                    if hi > lo:
                        g["gap"] |= lo != g["cursor"]
                        g["cursor"] = hi
                        g["covered_s"] += hi-lo
                        g["integral"] = _add(g["integral"], _integral(piece, lo, hi))
                yield piece
        last,prev = t,y


def _trace(stack, gates, *, path, field, unit, site, kind="point", point_m=None,
           location=None, offset_s=0., mask=None, max_gap_s=None):
    if kind not in ("point", "interval", "cumulative") or not all(
            isinstance(s,str) and s.strip() for s in (field, unit, site)):
        raise ValueError("check kind, field, unit and site")
    if max_gap_s is not None and _number(max_gap_s) <= 0:
        raise ValueError("positive max_gap_s required")
    rows, model, start, info, fields = _source(stack, path)
    units = dict(temperature_K="K", relative_m="m", inertial_m="m", stress_Pa="Pa",
                 total_stress_Pa="Pa", velocity_m_s="m/s", support_N="N")
    expected = units.get(field.split("/")[0])
    if expected and unit != expected:
        raise ValueError("field unit mismatch")
    for name, spec in fields.items():
        prefix = spec.get("path", name)
        if (field == prefix or field.startswith(prefix+"/")) and spec.get("unit") != unit:
            raise ValueError("field unit mismatch")
    if info["analysis"] == "jsonl" and (field not in fields or fields[field]["site"] != site
                                           or fields[field]["unit"] != unit
                                           or fields[field].get("kind","point") != kind):
        raise ValueError("unknown measurement site or field")
    info.update(field=field, unit=unit, site=site, kind=kind, point_m=point_m,
                location=location, offset_s=offset_s, mask=mask, max_gap_s=max_gap_s)
    if info["analysis"] == "hot_etalon" and point_m is not None:
        if field != "backing/stress_Pa" or location != "cells" or unit != "Pa":
            raise ValueError("sample backing/stress_Pa in cells or use a direct network path")
    sample = _probe(model, field, point_m, location, info)
    return _segments(rows, sample, info, start, gates, kind, _number(offset_s), mask, max_gap_s), info


def _common(l, r):
    x,y = next(l,None),next(r,None)
    duration = norm = 0.
    left = right = peak = None
    while x and y:
        lo,hi = max(x[0],y[0]),min(x[1],y[1])
        if hi > lo:
            left = _add(left, _integral(x,lo,hi))
            right = _add(right, _integral(y,lo,hi))
            if left.shape != right.shape:
                raise ValueError("different vector dimensions")
            a,b = (_value(y,t)-_value(x,t) for t in (lo,hi))
            duration += hi-lo
            norm = math.hypot(norm, math.sqrt((hi-lo)/6)*math.hypot(*a,*b,*(a+b)))
            for t,d in ((lo,a),(hi,b)):
                size = math.hypot(*d)
                if peak is None or size > peak["norm"]:
                    peak = dict(time_s=t, norm=size, difference=d.tolist())
        tx,ty = x[1],y[1]
        if tx <= ty:
            x = next(l,None)
        if ty <= tx:
            y = next(r,None)
    for stream in (l,r):
        for _ in stream:
            pass
    return dict(compared_s=duration, rms=norm/math.sqrt(duration) if duration else None,
                peak=peak, left_integral=None if left is None else left.tolist(),
                right_integral=None if right is None else right.tolist())


def _finish(g, point):
    complete = g.pop("cursor") == g["end_s"]
    complete &= not g.pop("gap")
    total = g["integral"]
    g["integral"] = None if total is None else total.tolist()
    value = total/(g["end_s"]-g["start_s"]) if point and complete else total
    g["value"] = value.tolist() if complete else None
    return value if complete else None


def compare(left, right, *, gates=()):
    """Pair independent gates. Point readings compare means, amounts compare totals."""
    pairs = [dict(left=_gate(a),right=_gate(b)) for a,b in gates]
    with ExitStack() as stack, np.errstate(over="raise", invalid="raise", divide="raise"):
        l,a = _trace(stack,[p["left"] for p in pairs],**left)
        r,b = _trace(stack,[p["right"] for p in pairs],**right)
        point = a["kind"] == "point"
        if (point != (b["kind"] == "point") or any(a[k] != b[k] for k in ("frame","unit","site"))
                or (a["point_m"] is not None and b["point_m"] is not None and
                    not np.array_equal(a["point_m"], b["point_m"]))):
            raise ValueError("check probe identity, unit, frame and amount semantics")
        result = _common(l,r)
        if "components" in a and "components" in b and a["components"] != b["components"]:
            raise ValueError("different vector dimensions")
        for pair in pairs:
            x,y = (_finish(g,point) for g in (pair["left"],pair["right"]))
            pair["difference"] = None if x is None or y is None else (y-x).tolist()
        report = dict(left=a,right=b,gates=pairs,signal="point" if point else "rate",**result)
        json.dumps(report,allow_nan=False)
        return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    try:
        print(json.dumps(compare(**project.loads(parser.parse_args().job.read_text(encoding="utf8")))))
    except (ValueError,KeyError,TypeError,IndexError,ArithmeticError,sqlite3.Error,OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

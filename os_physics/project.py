"""Round-trip SI engineering cases and check stored readings on replay."""
import json
import math
from pathlib import Path
import platform
from importlib.metadata import version
from . import solve
from .study import read


def _unique(pairs):
    result = {}
    for k,v in pairs:
        if k in result:
            raise ValueError(f"duplicate JSON key {k!r}")
        result[k] = v
    return result


def loads(raw):
    """Reject duplicated inputs rather than silently discarding physical data."""
    data = json.loads(raw, object_pairs_hook=_unique)
    json.dumps(data, allow_nan=False)
    return data


def _environment():
    return dict(python=platform.python_version(), numpy=version("numpy"), scipy=version("scipy"))


def record(case, *, source, revision, readings):
    """Store caller-supplied provenance alongside inputs, fields and scalar tolerances."""
    if not all(isinstance(s,str) and s.strip() for s in (source,revision)) or not readings:
        raise ValueError("provide source, revision and reading tolerances")
    # Normalize JSON keys before solving, including fixed temperature node numbers.
    case = loads(json.dumps(case, allow_nan=False))
    fields = solve(case)
    data = dict(format="os-physics/project-1", case=case, fields=fields,
                source=source, revision=revision, environment=_environment(), readings=readings)
    _compare(data, fields)
    return data


def _compare(data, fields):
    rows = {}
    for key,spec in data["readings"].items():
        stored,current = read(data["fields"],key),read(fields,key)
        tolerance = spec["absolute"]
        if (not isinstance(spec["unit"], str) or not spec["unit"].strip()
                or not all(isinstance(v,(int,float)) and not isinstance(v,bool) and math.isfinite(v)
                           for v in (stored,current,tolerance)) or tolerance<0):
            raise ValueError(f"{key} requires finite scalar readings, units and absolute tolerance")
        rows[key] = dict(stored=stored, current=current, difference=current-stored,
                         unit=spec["unit"], absolute=tolerance, within=bool(abs(current-stored)<=tolerance))
    if not rows:
        raise ValueError("specify at least one reading")
    return rows


def replay(data):
    """Rerun a saved case. Compare only selected outputs."""
    if data["format"] != "os-physics/project-1":
        raise ValueError("unsupported project format")
    rows = _compare(data, solve(data["case"]))
    return dict(readings=rows, within=all(row["within"] for row in rows.values()),
                source=data["source"], recorded_revision=data["revision"],
                recorded_environment=data["environment"], environment=_environment())


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("--record",type=Path,help="new project file")
    parser.add_argument("--settings",type=Path,help="source, revision and reading criteria JSON")
    parser.add_argument("--revision",help="record the actual source revision")
    args = parser.parse_args()
    try:
        data = loads(args.input.read_text(encoding="utf8"))
        if args.record and args.settings:
            settings = loads(args.settings.read_text(encoding="utf8"))
            if args.revision:
                settings["revision"] = args.revision
            blob = json.dumps(record(data,**settings), allow_nan=False, ensure_ascii=False)
            with args.record.open("x",encoding="utf8") as stream:
                stream.write(blob+"\n")
        elif args.record or args.settings:
            parser.error("specify --record and --settings together")
        else:
            result = replay(data)
            print(json.dumps(result, allow_nan=False))
            if not result["within"]:
                raise SystemExit(1)
    except (KeyError, TypeError, ValueError, IndexError, RuntimeError, OSError, AttributeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

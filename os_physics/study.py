"""Explicit variants for reproducible case comparisons."""
from copy import deepcopy
import json
import math



def _key(obj, part):
    if isinstance(obj, list):
        if not part.isdecimal() or int(part) >= len(obj):
            raise ValueError(f"invalid list index {part}")
        return int(part)
    if not isinstance(obj, dict) or part not in obj:
        raise ValueError(f"unknown path component {part}")
    return part


def read(obj, path):
    for part in path.split("/"):
        obj = obj[_key(obj, part)]
    return obj


def compare(base, variants, metrics, *, analysis=None):
    """Compare scalar outputs against the unmodified reference."""
    if not variants or not metrics or "reference" in variants:
        raise ValueError("specify variants and metrics, reference is reserved")
    from .project import run
    if analysis == "variants":
        raise ValueError("nested variant studies are unsupported")
    aliases = metrics if isinstance(metrics,dict) else {path:path for path in metrics}
    if any(not isinstance(path,str) or not path for path in aliases.values()):
        raise ValueError("metrics require nonempty output paths")
    rows = []
    for name, edits in [("reference", {}), *variants.items()]:
        case = deepcopy(base)
        try:
            for path, value in edits.items():
                head, sep, tail = path.rpartition("/")
                parent = read(case, head) if sep else case
                parent[_key(parent, tail)] = deepcopy(value)
            result = run(case,analysis)
            values = {name:read(result,path) for name,path in aliases.items()}
            for key, v in values.items():
                if v is not None and (isinstance(v, bool) or not isinstance(v, (int, float))
                                      or not math.isfinite(v)):
                    raise ValueError(f"{key} requires scalar numeric output or null")
            if not rows:
                ref = values
            delta = {k: None if v is None or ref[k] is None else v-ref[k]
                     for k,v in values.items()}
            rows.append(dict(name=name, changes=edits, values=values, delta=delta))
        except (KeyError, IndexError, ValueError, TypeError, ArithmeticError, RuntimeError, AttributeError) as exc:
            raise ValueError(f"variant {name}: {exc}") from exc
    output = dict(kind=base["kind"] if analysis is None else analysis,
                  metadata=base.get("metadata", {}), rows=rows)
    if isinstance(metrics,dict):
        output["metrics"] = metrics
    return output


def frontier(base, designs, scenarios, metrics, *, analysis=None, select=None):
    """Compare feasible designs on worst-case objectives across named scenarios."""
    from .project import run

    if not designs or not scenarios or not metrics or analysis=="frontier":
        raise ValueError("provide designs, scenarios, metrics and a non-frontier solver")
    directions = {}
    for key,spec in metrics.items():
        if (set(spec)-{"path","unit","goal","min","max"} or not spec.get("path")
                or not spec.get("unit") or not {"min","max","goal"} & spec.keys()):
            raise ValueError("each metric needs path, unit and bounds or goal")
        if "goal" in spec:
            if spec["goal"] not in ("min","max"):
                raise ValueError("choose min or max goal")
            directions[key] = 1 if spec["goal"]=="min" else -1
        for bound in ("min","max"):
            if bound in spec and (type(spec[bound]) not in (int,float) or not math.isfinite(spec[bound])):
                raise ValueError("give finite metric bounds")
        if spec.get("min",-math.inf)>spec.get("max",math.inf):
            raise ValueError("inverted metric bounds")
    if not directions:
        raise ValueError("give at least one objective")
    if select is not None:
        if (not isinstance(select,(tuple,list)) or len(select)!=2 or
                select[0] not in designs or select[1] not in scenarios):
            raise ValueError("select a [design, scenario] pair")
        designs = {select[0]: designs[select[0]]}
        scenarios = {select[1]: scenarios[select[1]]}
    reports = {}
    for design,edits in designs.items():
        cases = {}
        incomplete = failed = False
        for name,loads in scenarios.items():
            case = deepcopy(base)
            paths = [*edits,*loads]
            for i,path in enumerate(paths):
                if any((path+"/").startswith(p+"/") or (p+"/").startswith(path+"/")
                       for p in paths[:i]):
                    raise ValueError(f"overlapping edits for {design}/{name}: {path}")
                if any(p.isdecimal() and p!=str(int(p)) for p in path.split("/")):
                    raise ValueError("use canonical decimal path indices")
                head,sep,tail = path.rpartition("/")
                parent = read(case,head) if sep else case
                parent[_key(parent,tail)] = deepcopy((edits if i<len(edits) else loads)[path])
            if select is not None:
                return dict(design=design,scenario=name,inputs=case,analysis=analysis,
                            fields=run(case,analysis))
            try:
                result = run(case,analysis)
            except (ValueError,RuntimeError,ArithmeticError) as exc:
                cases[name] = dict(error=str(exc),error_type=type(exc).__name__)
                incomplete = True
                continue
            values,violations,missing = {},[],[]
            for key,spec in metrics.items():
                v = read(dict(inputs=case,fields=result),spec["path"])
                values[key] = v
                if v is None:
                    missing.append(key)
                elif type(v) not in (int,float) or not math.isfinite(v):
                    raise ValueError(f"{key} needs a scalar or null")
                elif not spec.get("min",-math.inf)<=v<=spec.get("max",math.inf):
                    violations.append(key)
            cases[name] = dict(values=values,violations=violations,missing=missing)
            incomplete |= bool(missing)
            failed |= bool(violations)
        status = "violated" if failed else "unresolved" if incomplete else "feasible"
        row = reports[design] = dict(status=status,incomplete=incomplete,cases=cases)
        if not incomplete:
            row["worst"] = {}
            for key,sign in directions.items():
                worst = max(cases,key=lambda name:sign*cases[name]["values"][key])
                row["worst"][key] = dict(scenario=worst,value=cases[worst]["values"][key])
    feasible = {name:row for name,row in reports.items() if row["status"]=="feasible"}
    front = []
    for name,row in feasible.items():
        better = []
        for other,alt in feasible.items():
            gaps = [sign*(alt["worst"][key]["value"]-row["worst"][key]["value"])
                    for key,sign in directions.items()]
            if max(gaps)<=0 and min(gaps)<0:
                better.append(other)
        row["dominated_by"] = better
        if not better:
            front.append(name)
    return dict(metrics=metrics,designs=reports,frontier=front)


def main():
    import argparse
    from pathlib import Path
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("study", type=Path)
    args = parser.parse_args()
    from .project import loads
    try:
        base = loads(args.base.read_text(encoding="utf8"))
        study = loads(args.study.read_text(encoding="utf8"))
        print(json.dumps(compare(base, **study), allow_nan=False))
    except (ValueError, TypeError, OSError, AttributeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

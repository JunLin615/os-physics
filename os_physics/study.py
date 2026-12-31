"""Explicit variants for reproducible case comparisons."""
from copy import deepcopy
import json
import math

from . import _field_metrics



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


def frontier(base, designs, scenarios, metrics, *, analysis=None, select=None, meshes=None, ranges=None, groups=None):
    """Compare feasible designs on worst-case objectives across named scenarios."""
    grid = _Grid(base, designs, scenarios, metrics, analysis, meshes, ranges, groups)
    if select is not None:
        return grid.solve(grid.index(select))
    return grid.report(grid.evaluate(i) for i in range(grid.size))


def _validate(designs, scenarios, metrics, analysis):
    if not designs or not scenarios or not metrics or analysis=="frontier":
        raise ValueError("provide designs, scenarios, metrics and a non-frontier solver")
    directions = {}
    for key,spec in metrics.items():
        if (set(spec)-{"path","unit","goal","min","max","reduce","require_true"} or not spec.get("path")
                or not spec.get("unit") or not {"min","max","goal"} & spec.keys()):
            raise ValueError("each metric needs path, unit and bounds or goal")
        _field_metrics.validate(spec)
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
    return directions


def _edited(base, *groups):
    case = deepcopy(base)
    seen = []
    for edits in groups:
        for path, value in edits.items():
            if any((path+"/").startswith(p+"/") or (p+"/").startswith(path+"/")
                   for p in seen):
                raise ValueError(f"overlapping edits at {path}")
            if any(p.isdecimal() and p != str(int(p)) for p in path.split("/")):
                raise ValueError("use canonical decimal path indices")
            seen.append(path)
            head, sep, tail = path.rpartition("/")
            parent = read(case, head) if sep else case
            parent[_key(parent, tail)] = deepcopy(value)
    return case


class _Grid:
    """Mixed-radix indexing avoids constructing the Cartesian product."""

    def __init__(self, base, designs, scenarios, metrics, analysis=None, meshes=None, ranges=None, groups=None):
        self.directions = _validate(designs, scenarios, metrics, analysis)
        self.base, self.designs, self.scenarios = base, designs, scenarios
        self.metrics, self.analysis = metrics, analysis
        self.expanded = meshes is not None or ranges is not None or groups is not None
        self.meshes = {"base": {}} if meshes is None else meshes
        self.ranges = {} if ranges is None else dict(sorted(ranges.items()))
        if not self.meshes or any(not isinstance(k,str) or not k
                                  for d in (self.meshes,designs,scenarios) for k in d):
            raise ValueError("provide named meshes, designs and scenarios")
        self.axes = [list(d) for d in (designs, scenarios)]
        if self.expanded:
            self.axes.append(list(self.meshes))
        for path, (low, high, count) in self.ranges.items():
            if (type(count) is not int or count < 2 or not low < high or
                    any(type(x) not in (int,float) or not math.isfinite(x) for x in (low,high))):
                raise ValueError(f"{path} requires increasing finite bounds and sample count >= 2")
            self.axes.append(range(count))
        self.groups = {}
        occupied = set(self.ranges)
        for name, choices in sorted(({} if groups is None else groups).items()):
            if not name or not isinstance(choices, dict) or not choices:
                raise ValueError("provide named groups of jointly varying edits")
            paths = set()
            for label, edits in choices.items():
                if not isinstance(label, str) or not label or not isinstance(edits, dict):
                    raise ValueError("provide named edit maps in each group")
                _edited(base, edits)
                paths.update(edits)
            if occupied & paths:
                raise ValueError(f"overlapping edits in group {name}")
            occupied.update(paths)
            self.groups[name] = choices
            self.axes.append(list(choices))
        self.size = math.prod(map(len,self.axes))
        self.width = self.size // len(designs) // len(scenarios)

    def index(self, selection):
        if not isinstance(selection,(tuple,list)) or len(selection) != len(self.axes):
            raise ValueError("select design, scenario and any mesh, range indices and group labels")
        i = 0
        for axis, key in zip(self.axes, selection):
            if isinstance(axis,range) and type(key) is not int:
                raise ValueError("select integer range indices")
            i = i*len(axis)+axis.index(key)
        return i

    def point(self, i):
        if not 0 <= i < self.size:
            raise IndexError(i)
        keys = []
        for axis in reversed(self.axes):
            i, pos = divmod(i,len(axis))
            keys.append(axis[pos])
        keys.reverse()
        params = {}
        for (path,(low,high,count)), k in zip(self.ranges.items(),keys[3:]):
            t = k/(count-1)
            params[path] = low*(1-t)+high*t
        labels = keys[3+len(self.ranges):]
        for choices, label in zip(self.groups.values(), labels, strict=True):
            params.update(deepcopy(choices[label]))
        return dict(select=keys, parameters=params)

    def inputs(self, point):
        design, scenario, *rest = point["select"]
        return _edited(self.base,self.designs[design],self.scenarios[scenario],
                       self.meshes[rest[0]] if rest else {},point["parameters"])

    def solve(self, i):
        from .project import run
        point = self.point(i)
        case = self.inputs(point)
        design, scenario = point["select"][:2]
        return dict(design=design,scenario=scenario,inputs=case,analysis=self.analysis,
                    fields=run(case,self.analysis),**(point if self.expanded else {}))

    def evaluate(self, i, *, capture=None):
        from .project import run
        point = self.point(i)
        case = self.inputs(point)
        row = point if self.expanded else {}
        try:
            result = run(case,self.analysis)
        except (KeyError, IndexError, TypeError, ValueError, RuntimeError, ArithmeticError) as exc:
            return dict(row,error=str(exc),error_type=type(exc).__name__)
        if capture is not None:
            capture(result)
        return self.summary(point, case, result)

    def summary(self, point, case, result):
        row = point if self.expanded else {}
        values, violations, missing = {}, [], []
        for key,spec in self.metrics.items():
            try:
                details = {}
                v = _field_metrics.measure(dict(inputs=case, fields=result), spec, details)
                if details:
                    row.setdefault("reductions", {})[key] = details
            except (ValueError, OverflowError) as exc:
                row.setdefault("metric_errors",{})[key] = str(exc)
                v = None
            values[key] = v
            if v is None:
                missing.append(key)
            elif type(v) not in (int,float) or not math.isfinite(v):
                raise ValueError(f"{key} needs a scalar or null")
            elif not spec.get("min",-math.inf) <= v <= spec.get("max",math.inf):
                violations.append(key)
        return dict(row,values=values,violations=violations,missing=missing)

    def report(self, rows):
        reports = {}
        rows = iter(rows)
        for design in self.designs:
            cases, worst = {}, {}
            incomplete = failed = split = False
            for name in self.scenarios:
                samples = [next(rows) for _ in range(self.width)]
                cases[name] = dict(samples=samples) if self.expanded else samples[0]
                for start in range(self.width // len(self.meshes)):
                    group = samples[start::self.width // len(self.meshes)]
                    bad = sum(bool(r.get("violations")) for r in group)
                    failed |= bad == len(group)
                    split |= 0 < bad < len(group)
                for sample in samples:
                    incomplete |= "error" in sample or bool(sample.get("missing"))
                    for key,sign in self.directions.items():
                        v = sample.get("values",{}).get(key)
                        if v is not None and (key not in worst or sign*v > sign*worst[key]["value"]):
                            worst[key] = dict(scenario=name,value=v)
                            if self.expanded:
                                worst[key]["select"] = sample["select"]
            status = "violated" if failed else "unresolved" if incomplete or split else "feasible"
            row = reports[design] = dict(status=status,incomplete=incomplete,cases=cases)
            if self.expanded:
                row.update(mesh_disagreement=split, observed_worst=worst)
            if not incomplete:
                row["worst"] = worst
        result = _pareto(reports,self.metrics,self.directions)
        if self.expanded:
            result.update(meshes=self.meshes,ranges=self.ranges)
            if self.groups:
                result["groups"] = self.groups
        return result


def _pareto(reports, metrics, directions):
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

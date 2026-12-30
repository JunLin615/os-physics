"""Re-evaluate explicit scientific comparisons on stored and recomputed fields."""
import argparse
import json
from importlib.metadata import version
import platform
from pathlib import Path

from os_physics.field_changes import compare
from os_physics.project import loads, run
from os_physics.study import read


def evaluate(fields, left, right, unit):
    """Compare two paths, or one path and a constant in the same units."""
    a = read(fields, left)
    b = read(fields, right) if isinstance(right, str) else right
    if not unit.strip() or any(type(x) not in (int, float) for x in (a, b)):
        raise ValueError("require numeric operands and a unit")
    return dict(left=a, right=b, relation="<" if a < b else ">" if a > b else "=")


def inspect_case(data, rules):
    stored = data["fields"]
    current = run(data["case"], data["analysis"])
    rows = []
    for rule in rules:
        try:
            old = evaluate(stored, **rule)
            new = evaluate(current, **rule)
            rows.append(dict(rule=rule, stored=old, current=new,
                             changed=old["relation"] != new["relation"]))
        except (ValueError, TypeError, AttributeError) as exc:
            rows.append(dict(rule=rule, unresolved=str(exc)))
    return dict(comparisons=rows, fields_equal=not compare(stored, current))


def audit(directory, studies):
    results = {}
    for name, rules in studies.items():
        try:
            if not name.isidentifier() or not isinstance(rules, list) or not rules:
                raise ValueError("expected a named analysis and nonempty comparison list")
            data = loads((directory/(name+".json")).read_text(encoding="utf8"))
            if data["analysis"] != name or data["format"] != "os-physics/project-2":
                raise ValueError("expected matching named project")
            results[name] = inspect_case(data, rules)
            results[name]["revision"] = data["revision"]
        except (ValueError, KeyError, TypeError, RuntimeError, IndexError,
                AttributeError, ArithmeticError, OSError) as exc:
            results[name] = dict(unresolved=str(exc))
    stable = bool(results) and all(
        "unresolved" not in r and all(c.get("changed") is False for c in r["comparisons"])
        for r in results.values())
    environment = dict(python=platform.python_version())
    environment.update({key: version(key) for key in ("numpy", "scipy", "mpmath")})
    return dict(relations_unchanged=stable, environment=environment, results=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("rules", type=Path)
    args = parser.parse_args()
    report = audit(args.directory, loads(args.rules.read_text(encoding="utf8")))
    print(json.dumps(report, allow_nan=False))
    raise SystemExit(0 if report["relations_unchanged"] else 1)

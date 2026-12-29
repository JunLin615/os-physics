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

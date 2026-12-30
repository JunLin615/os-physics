"""Locate changes in archived JSON fields without changing reading criteria."""
from fractions import Fraction
import math


def compare(stored, current):
    """Group differences by key path with null for list positions.

    Keep the first example for structural changes and the locations of
    the largest absolute and scaled differences per numeric path. Array
    entries are compared by index. No matching, rescaling or tolerance.
    """
    groups = {}

    def add(pattern, path, kind, a, b):
        item = groups.setdefault((pattern, kind), dict(pattern=list(pattern), kind=kind, count=0))
        item["count"] += 1
        example = dict(path=list(path), stored=a, current=b)
        if kind != "number":
            item.setdefault("example", example)
            return
        # Preserve individual transitions even when larger differences in
        # the same array dominate both extrema. No implicit zero band.
        if (a > 0) - (a < 0) != (b > 0) - (b < 0):
            item.setdefault("sign_changes", []).append(example)
        if type(a) is int and type(b) is int:
            item.setdefault("integer_changes", []).append(example)
        delta = abs(Fraction(a)-Fraction(b))
        scale = max(abs(Fraction(a)), abs(Fraction(b)))
        for name, size in (("absolute", delta), ("scaled", delta/scale)):
            if name not in item or size > item[name]["magnitude"]:
                item[name] = dict(example, magnitude=size)

    def visit(a, b, path, pattern):
        if isinstance(a, dict) and isinstance(b, dict):
            for k in sorted(a.keys() | b.keys()):
                if k not in a or k not in b:
                    add(pattern+(k,), path+(k,), "key", k in a, k in b)
                else:
                    visit(a[k], b[k], path+(k,), pattern+(k,))
        elif isinstance(a, list) and isinstance(b, list):
            if len(a) != len(b):
                add(pattern, path, "length", len(a), len(b))
            for i, (x, y) in enumerate(zip(a, b)):
                visit(x, y, path+(i,), pattern+(None,))
        elif type(a) in (int, float) and type(b) in (int, float):
            if a != b:
                add(pattern, path, "number", a, b)
        elif type(a) is not type(b):
            add(pattern, path, "type", type(a).__name__, type(b).__name__)
        elif a != b:
            add(pattern, path, "value", a, b)

    visit(stored, current, (), ())
    for item in groups.values():
        if item["kind"] == "number":
            for name in ("absolute", "scaled"):
                hit = item[name]
                try:
                    hit["magnitude"] = float(hit["magnitude"])
                except OverflowError:
                    hit["magnitude"] = None
                if hit["magnitude"] is not None and not math.isfinite(hit["magnitude"]):
                    hit["magnitude"] = None
    return list(groups.values())

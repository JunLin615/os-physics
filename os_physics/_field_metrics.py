"""Reduce explicit JSON list axes without retaining a flattened field."""
import math


def validate(spec):
    if "require_true" in spec:
        guards = spec["require_true"]
        if not isinstance(guards, list) or not guards:
            raise ValueError("require_true needs a nonempty list of field paths")
        for path in guards:
            _parts(path)
    if "reduce" in spec:
        if spec["reduce"] not in ("min", "max", "max_abs", "max_norm", "sum", "last"):
            raise ValueError("choose min, max, max_abs, max_norm, sum or last reduction")
        axes = _parts(spec["path"]).count("*")
        if not axes or (spec["reduce"] == "last" and axes != 1):
            raise ValueError("use explicit * list axes, exactly one for last")


def _parts(path):
    if not isinstance(path, str) or not all(path.split("/")):
        raise ValueError("give nonempty slash-separated paths")
    return path.split("/")


def _samples(obj, parts, path=()):
    from .study import _key
    if not parts:
        yield "/".join(path), obj
    elif parts[0] == "*":
        if not isinstance(obj, list) or not obj:
            raise ValueError(f"expected nonempty list at {'/'.join(path)}")
        for i, child in enumerate(obj):
            yield from _samples(child, parts[1:], (*path, str(i)))
    else:
        try:
            key = _key(obj, parts[0])
        except ValueError as exc:
            raise ValueError(f"{exc} under {'/'.join(path)}") from exc
        yield from _samples(obj[key], parts[1:], (*path, parts[0]))


def _number(v, path):
    if type(v) not in (int, float) or not math.isfinite(v):
        raise ValueError(f"expected finite scalar at {path}")
    return v


def measure(root, spec, details):
    from .study import read
    for guard in spec.get("require_true", ()):
        for path, flag in _samples(root, _parts(guard)):
            if flag is not True:
                raise ValueError(f"required true at {path}")
    if "reduce" not in spec:
        return read(root, spec["path"])
    mode = spec["reduce"]
    samples = _samples(root, _parts(spec["path"]))
    if mode == "sum":
        def terms():
            for i, (path, value) in enumerate(samples, 1):
                details["count"] = i
                yield _number(value, path)
        return _number(math.fsum(terms()), spec["path"])
    best = None
    width = None
    for i, (path, value) in enumerate(samples, 1):
        if mode == "max_norm":
            if not isinstance(value, list) or not value or width not in (None, len(value)):
                raise ValueError(f"expected consistent nonempty vector at {path}")
            width = len(value)
            scalar = _number(math.hypot(*(_number(v, path) for v in value)), path)
        else:
            scalar = _number(value, path)
            if mode == "max_abs":
                scalar = abs(scalar)
        if best is None or mode == "last" or (scalar < best if mode == "min" else scalar > best):
            best = scalar
            details.update(path=path, sample=value)
        details["count"] = i
    return best

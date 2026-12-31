"""Compose installed SI models and analyses by explicit JSON field paths."""
from copy import deepcopy

from .project import run
from .study import _key, read


def _path(value):
    if not isinstance(value, str) or not value or any(not part for part in value.split("/")):
        raise ValueError("use a nonempty slash-separated path")
    return value


def _bind(case, bindings, resolve):
    if not isinstance(bindings, dict):
        raise ValueError("bind must map existing input paths to source paths")
    destinations = set()
    for destination, source in bindings.items():
        parent = case
        parts = _path(destination).split("/")
        path = ()
        for part in parts[:-1]:
            key = _key(parent, part)
            path += (key,)
            parent = parent[key]
        key = _key(parent, parts[-1])
        path += (key,)
        if any(p[:len(path)] == path or path[:len(p)] == p for p in destinations):
            raise ValueError(f"overlapping bindings at {destination}")
        destinations.add(path)
        parent[key] = deepcopy(resolve(_path(source)))


def solve(*, source, steps, inputs=None):
    """Run ordered named steps, retaining resolved inputs and complete outputs."""
    return _walk(source, steps, inputs)


def _walk(source, steps, inputs, inspect_step=None):
    if not isinstance(source, str) or not source.strip():
        raise ValueError("name the workflow source")
    if not isinstance(steps, list) or not steps or (inputs is not None and not isinstance(inputs, dict)):
        raise ValueError("supply a nonempty steps list and optional inputs object")
    context = dict(inputs=inputs or {}, steps={})
    for index, step in enumerate(steps):
        if not isinstance(step, dict) or set(step)-{"name", "case", "analysis", "bind"}:
            raise ValueError(f"invalid workflow step {index}")
        name = step.get("name")
        if (not isinstance(name, str) or not name.strip() or "/" in name
                or name in context["steps"]):
            raise ValueError(f"step {index} needs a unique name without slashes")
        try:
            deferred = []

            def resolve(path):
                if inspect_step is None:
                    return read(context, path)
                value = context
                for part in path.split("/"):
                    if value is Ellipsis:
                        break
                    value = value[_key(value, part)]
                if value is Ellipsis:
                    deferred.append(path)
                return value

            base = step["case"]
            if isinstance(base, str):
                base = resolve(_path(base))
            if base is not Ellipsis and not isinstance(base, dict):
                raise ValueError("case must be an object or a path to one")
            case = deepcopy(base)
            bindings = step.get("bind", {})
            if case is Ellipsis:
                for destination, path in bindings.items():
                    _path(destination)
                    resolve(_path(path))
            else:
                _bind(case, bindings, resolve)
            analysis = step.get("analysis")
            if "analysis" in step and (not isinstance(analysis, str) or not analysis.strip()):
                raise ValueError("name an installed analysis")
            if inspect_step is None:
                fields = run(deepcopy(case), analysis)
            else:
                inspect_step(name, case, analysis, deferred)
                fields = Ellipsis
            context["steps"][name] = dict(case=case, analysis=analysis, fields=fields)
        except (KeyError, IndexError, ValueError, TypeError, ArithmeticError, RuntimeError,
                AttributeError, OSError) as exc:
            raise ValueError(f"workflow step {name}: {exc}") from exc
    return dict(source=source, steps=context["steps"])

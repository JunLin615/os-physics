"""Static inspection of concrete installed cases without running their solvers."""
from importlib import import_module
from inspect import signature

from . import _MODELS, project
from .study import read
from .workflow import _walk


def _summary(value):
    if isinstance(value, list):
        return dict(type="array", size=len(value))
    if isinstance(value, dict):
        return dict(type="object", size=len(value))
    if isinstance(value, str):
        return dict(type="string", size=len(value))
    return dict(type="null" if value is None else
                "boolean" if isinstance(value, bool) else "number")


def _children(value):
    result = _summary(value)
    if isinstance(value, dict):
        result["children"] = {key: _summary(child) for key, child in value.items()}
    if isinstance(value, list) and value:
        result["first"] = _summary(value[0])
    return result


def _check(case, analysis):
    optional = {}
    if analysis is None:
        if case is Ellipsis or case.get("kind") is Ellipsis:
            return dict(deferred_signature=True)
        kind = case.get("kind")
        if kind not in _MODELS:
            raise ValueError(f"unknown model {kind!r}, see --list")
        method = import_module(f".{kind}", __package__).solve
        args = {k: v for k, v in case.items() if k not in ("kind", "metadata")}
    else:
        kind = analysis
        method = project._methods().get(kind)
        if method is None:
            if kind not in project._extensions():
                raise ValueError(f"unknown analysis {kind!r}, see --list-analyses or --list-extensions")
            method, _ = project._extensions()[kind]
            optional = project.extensions()[kind]
        args = case
    sig = signature(method)
    if args is not Ellipsis:
        sig.bind(**args)
    return dict(method=kind, signature=str(sig), deferred_signature=args is Ellipsis,
                modules=optional.get("modules", []), missing=optional.get("missing", []))


def inspect_input(case, *, analysis=None, workflow=False, paths=None):
    """Report actual JSON structure, callable arguments and deferred field reads."""
    if not isinstance(case, dict) or (workflow and analysis is not None):
        raise ValueError("supply one model, analysis or workflow object")
    report = dict(inputs={p: _children(read(case, p) if p else case)
                          for p in (paths or [""])})
    if not workflow:
        return dict(report, **_check(case, analysis))
    steps = {}

    def inspect_step(name, bound, method, deferred):
        steps[name] = dict(_check(bound, method), deferred_sources=deferred)

    _walk(**{"inputs": None, **case}, inspect_step=inspect_step)
    return dict(report, steps=steps)

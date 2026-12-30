"""Run one module-grouped unittest shard or check its peers against discovery."""
import argparse
import importlib.metadata
import json
import os
from pathlib import Path
import subprocess
import sys
import unittest


def environment():
    def git(*args):
        return subprocess.check_output(["git",*args],text=True).strip()

    if git("status","--porcelain"):
        raise ValueError("use a clean checkout and keep reports outside it")
    packages = {}
    wheels = {}
    for name in ("numpy","scipy","mpmath","meshio","scikit-fem"):
        try:
            package = importlib.metadata.distribution(name)
            packages[name] = package.version
            wheels[name] = package.read_text("WHEEL")
        except importlib.metadata.PackageNotFoundError:
            packages[name] = None
    return dict(revision=git("rev-parse","HEAD"), python=sys.version, packages=packages,
                wheels=wheels, warnings=sys.warnoptions,
                threads={k:os.getenv(k) for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS")})


def flatten(suite):
    for test in suite:
        if isinstance(test,unittest.TestSuite):
            yield from flatten(test)
        else:
            yield test


def split(tests, parts):
    ids = [test.id() for test in tests]
    if len(ids) != len(set(ids)):
        raise ValueError("duplicate discovered test IDs")
    modules = list(dict.fromkeys(type(t).__module__ for t in tests))
    if not 1 <= parts <= len(modules):
        raise ValueError("need at least one module per shard")
    owner = {name:i%parts for i,name in enumerate(modules)}
    groups = [[] for _ in range(parts)]
    for test in tests:
        groups[owner[type(test).__module__]].append(test)
    return groups


def run(group, header, stream, log):
    def emit(row):
        print(json.dumps(row), file=stream, flush=True)

    class Result(unittest.TextTestResult):
        def addSuccess(self, test):
            super().addSuccess(test)
            emit(test.id())

    emit(header)
    result = unittest.TextTestRunner(stream=log, verbosity=2, resultclass=Result).run(
        unittest.TestSuite(group))
    ok = (result.wasSuccessful() and not result.skipped and not result.expectedFailures
          and result.testsRun == len(group))
    emit(dict(complete=ok, ran=result.testsRun, skipped=len(result.skipped),
              expected_failures=len(result.expectedFailures)))
    return ok


def verify(groups, header, paths):
    """Require a terminal success and each exact success ID, in order."""
    seen = set()
    for path in paths:
        with Path(path).open(encoding="utf8") as stream:
            rows = [json.loads(line) for line in stream]
        if len(rows)<2 or not isinstance(rows[0],dict):
            raise ValueError(f"missing header or completion in {path}")
        index = rows[0].get("index")
        if type(index) is not int or not 0 <= index < len(groups) or index in seen:
            raise ValueError(f"invalid or repeated index in {path}")
        seen.add(index)
        ids = [t.id() for t in groups[index]]
        if rows[0] != dict(header,index=index):
            raise ValueError(f"settings or revision differ in {path}")
        if rows[1:-1] != ids:
            raise ValueError(f"success IDs differ from discovery in {path}")
        if rows[-1] != dict(complete=True,ran=len(ids),skipped=0,expected_failures=0):
            raise ValueError(f"missing clean completion in {path}")
    if len(seen) != len(groups):
        raise ValueError("missing shard")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parts",type=int,default=1)
    parser.add_argument("--pattern",default="test*.py")
    parser.add_argument("--index",type=int,default=0)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write",type=Path)
    mode.add_argument("--check",nargs="+",type=Path)
    mode.add_argument("--plan",action="store_true")
    args = parser.parse_args()
    env = environment()
    loader = unittest.TestLoader()
    tests = list(flatten(loader.discover("tests",pattern=args.pattern)))
    if loader.errors:
        parser.error("\n".join(loader.errors))
    groups = split(tests,args.parts)
    header = dict(**env,pattern=args.pattern,counts=list(map(len,groups)))
    if args.write:
        if args.write.resolve().is_relative_to(Path.cwd()):
            parser.error("write reports outside the checkout")
        if not 0 <= args.index < args.parts:
            parser.error("index must be zero based and smaller than parts")
        with args.write.open("x",encoding="utf8") as stream:
            return not run(groups[args.index],dict(header,index=args.index),stream,sys.stderr)
    if args.check:
        verify(groups,header,args.check)
    print(json.dumps(dict(header,discovered=len(tests),verified=bool(args.check))))
    return False


if __name__ == "__main__":
    sys.exit(main())

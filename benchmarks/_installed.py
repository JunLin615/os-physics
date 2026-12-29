"""Identify the source tree used by an installed replay outside the checkout."""
from pathlib import Path
import subprocess
import sys


def compare_sources(installed, checkout):
    def sources(root):
        return {p.relative_to(root): p.read_bytes() for p in root.rglob("*.py") if p.is_file()}

    actual, expected = sources(installed), sources(checkout)
    mismatches = [str(k) for k in sorted(actual.keys() | expected.keys())
                  if actual.get(k) != expected.get(k)]
    if not expected or mismatches:
        raise RuntimeError(f"installed sources differ from checkout ({', '.join(mismatches)}), "
                           "reinstall with python -m pip install .")


def revision_for(root, tmp, env):
    script = "import os_physics; print(os_physics.__file__)"
    path = subprocess.check_output([sys.executable, "-c", script], cwd=tmp, env=env, text=True)
    compare_sources(Path(path.strip()).resolve().parent, root/"os_physics")
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip()
    if subprocess.check_output(["git", "status", "--porcelain"], cwd=root):
        head += "-dirty"
    return head

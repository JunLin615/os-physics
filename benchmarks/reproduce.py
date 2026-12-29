"""Exercise the installed distribution from a temporary working directory."""
from importlib.metadata import version
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]


def run():
    examples = sorted((ROOT/"examples").glob("*.json"))
    environment = dict(os.environ, OPENBLAS_NUM_THREADS="1")
    environment.pop("PYTHONPATH", None)
    with TemporaryDirectory() as tmp:
        def command(*args, stdin=None, expected=0):
            proc = subprocess.run(args, input=stdin, capture_output=True, text=True,
                                  cwd=tmp, env=environment)
            if proc.returncode != expected:
                raise RuntimeError(f"{args} exited {proc.returncode}: {proc.stderr}")
            return proc

        python = sys.executable
        cli = Path(python).parent/("os-physics.exe" if os.name=="nt" else "os-physics")
        if not cli.is_file():
            raise RuntimeError("run from a virtual environment after python -m pip install .")
        models = json.loads(command(cli,"--list").stdout)
        # Use identical single-thread settings and compare the complete JSON values.
        rows = [json.loads(line) for line in command(cli,*examples).stdout.splitlines()]
        if len(rows)!=len(examples) or {r["kind"] for r in rows} != set(models):
            raise RuntimeError("example coverage does not match installed capabilities")
        script = """import json,sys,os_physics
for path in sys.argv[1:]:
    with open(path, encoding='utf8') as stream:
        print(json.dumps(os_physics.solve(json.load(stream)),allow_nan=False))
"""
        reference = command(python,"-c",script,*examples).stdout.splitlines()
        if len(reference)!=len(rows):
            raise RuntimeError("installed API output count mismatch")
        for path,row,line in zip(examples,rows,reference):
            if row != json.loads(line):
                raise RuntimeError(f"installed CLI/API disagree for {path.name}")
        result = command(cli,"-",examples[0],"--fields","kind",stdin='{"kind":"unknown"}',expected=2)
        if not json.loads(result.stderr)["error"] or json.loads(result.stdout)["kind"] != rows[0]["kind"]:
            raise RuntimeError("failed case interrupted batch or lost diagnostic")
        vtk = Path(tmp)/"sample.vtk"
        command(python,"-m","os_physics.export",ROOT/"examples/solid_gradient.json",vtk)
        if "CELL_TYPES" not in vtk.read_text():
            raise RuntimeError("VTK cell block missing")
        variants = json.loads(command(python,"-m","os_physics.study",
                                      ROOT/"examples/monitor_post.json",ROOT/"studies/mount.json").stdout)
        if variants["rows"][1]["values"]["settled_sample_s"] is not None:
            raise RuntimeError("unresolved settling should stay null")
        return dict(python=platform.python_version(),numpy=version("numpy"),scipy=version("scipy"),
                    models=sorted(models),examples=[p.name for p in examples],
                    variants=len(variants["rows"]),vtk_bytes=vtk.stat().st_size)


if __name__ == "__main__":
    print(json.dumps(run()))

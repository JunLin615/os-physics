"""Cross-check project replay against installed individual study commands."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
CASES = (
    ("calibration", "calibrate", "conductance_W_K/0", "W/K"),
    ("correlation", "correlate", "predicted_Hz/0", "Hz"),
    ("quality", "quality", "sag_rms_m", "m"),
    ("base_sweep", "base_sweep", "frequency_Hz/0", "Hz"),
    ("base_pulse", "base_history", "strain_J/1", "J"),
    ("support_noise", "identify", "holdout_chi_square", "1"),
)


def run():
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    if subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT):
        revision += "-dirty"
    environment = dict(os.environ, OPENBLAS_NUM_THREADS="1")
    environment.pop("PYTHONPATH", None)
    with tempfile.TemporaryDirectory() as tmp:
        def invoke(name, *args):
            return subprocess.check_output([sys.executable, "-m", "os_physics."+name, *args],
                                           cwd=tmp, env=environment, text=True)
        for name, analysis, key, unit in CASES:
            model = ROOT/"studies"/(name+".json")
            target = Path(tmp)/(name+".record.json")
            settings = Path(tmp)/"settings.json"
            settings.write_text(json.dumps(dict(source="synthetic replay", analysis=analysis,
                                                readings={key: dict(unit=unit, absolute=0)})))
            invoke("project", model, "--settings", settings, "--revision", revision, "--record", target)
            module = "base_response" if analysis.startswith("base_") else analysis
            original = json.loads(invoke(module, model))
            report = json.loads(invoke("project", target))
            if original != json.loads(target.read_text())["fields"] or not report["within"]:
                raise RuntimeError(f"installed study mismatch for {name}")
            print(json.dumps(dict(study=name, revision=revision, readings=report["readings"])))


if __name__ == "__main__":
    run()

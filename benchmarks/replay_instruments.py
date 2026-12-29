"""Save and replay installed instrument cases from a clean directory."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[1]
TANK = "mass_balance/tank/attempts/0/ledger/total/"
CASES = {
    "shoe_window": (["--emit"], None, {"area_history/mean_duration_s": "s",
                     "area_history/active_m2_s": "m² s", "b/uncovered_m2": "m²"}),
    "tank_split": (["--emit"], "tank_scale", {"wall_share/2/0": "1",
                   "wall_share_std/2/0": "1", "profiled_zero_W": "W",
                   "holdout/heat/total_exported_J": "J"}),
    "shoe_history": ([], "stop_starts",
                     {"changes/0/events/shifts_s/0": "s", "changes/0/temperature_K/absolute": "K",
                      "levels/1/heat_J": "J"}),
    "tank_power": (["--emit"], "tank_scale",
                   {"holdout/heat/total_exported_J": "J", "holdout/heat/export_loss_covariance_J2/0/0": "J²",
                    "parameters/eta_3": "1", "holdout/probe_rmse_K": "K"}),
    "probe_designs": (["--emit"], "identify",
                      {"estimates/0": "J/K", "estimates/1": "W/K", "estimates/2": "W/K",
                       "designs/warm bath/forecast_covariance/4/4": "K²"}),
    "fixture_patch": (["--emit", "--uniform", "--gap-nm", "17.21", "--bath-K", "298.98"],
                      "stop_bath", {"compression_N": "N", "heat_W": "W"}),
    "probe_window": (["--emit"], None,
                     {f"fields/thermometers/{name}/readout/windows/0/mean_K": "K"
                      for name in ("ideal", "fast", "slow")}),
    "tank_bath": (["--leak", ".01"], "calorimetry",
                  {TANK+key: "J" for key in ("exported_J", "bath_loss_J", "joint/std_J/2")}),
    "stop_crossing": ([],None,{"fields/stop_crossings/readout/crossings/0/bracket_s/0":"s",
                               "fields/stop_crossings/readout/crossings/1/bracket_s/1":"s"}),
    "stop_fit": (["--start-um","3","--retry-um","1.1"],"identify",
                 {"estimates/0":"m","estimates/1":"N/m³","starts/0/rank":"1"}),
    "mirror_exposure": ([],None,{"anchors/left/mirror_exposures/0/shape_variation_rms_m":"m",
                                  "anchors/left/mirror_exposures/0/gradient_covariance/0/0":"1"}),
    "curve_check": ([],None,{"restraint/check/indication_error_N/0":"N"}),
    "flow_delay": ([],"calorimetry",{"mass_balance/fit/offsets_s/0":"s",
                                      "mass_balance/fit/holdout_rmse_kg":"kg"}),
    "shared_trigger": (["--emit","100","-100"],"modal_design",
                       {"redundancy/within_joint_limit":"1","redundancy/best/worst_rms_m_sqrt_kg":"m √kg"}),
}


def check(destination, selected):
    env = dict(os.environ,OPENBLAS_NUM_THREADS="1")
    env.pop("PYTHONPATH",None)
    python = sys.executable
    cli = Path(python).parent/("os-physics.exe" if os.name=="nt" else "os-physics")
    revision = subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip()
    if subprocess.check_output(["git","status","--porcelain"],cwd=ROOT):
        revision += "-dirty"
    with TemporaryDirectory() as tmp:
        def invoke(*command, cwd=tmp, data=None):
            return subprocess.check_output(command,cwd=cwd,env=env,input=data,text=True)

        package = Path(invoke(python,"-c","import os_physics; print(os_physics.__file__)").strip()).parent
        def sources(folder):
            return {p.name:p.read_bytes() for p in folder.glob("*.py")}
        if sources(package) != sources(ROOT/"os_physics"):
            raise RuntimeError("installed sources differ from checkout; reinstall with python -m pip install .")
        folder = Path(tmp)
        if destination is not None:
            folder = destination.resolve()
            folder.mkdir()
        for name in selected:
            flags,method,units = CASES[name]
            raw = invoke(python,"-m","benchmarks."+name,*flags,cwd=ROOT)
            compiled = json.loads(invoke(cli,*(["--analysis",method] if method else []),"-",data=raw))
            request,settings = Path(tmp)/"case.json",Path(tmp)/"settings.json"
            request.write_text(raw,encoding="utf8")
            settings.write_text(json.dumps(dict(source=f"Synthetic benchmarks.{name} {flags}",
                revision=revision,analysis=method,readings={k:dict(unit=v,absolute=0) for k,v in units.items()})),
                encoding="utf8")
            path = folder/(name+".json")
            invoke(python,"-m","os_physics.project",request,"--settings",settings,"--record",path)
            saved = json.loads(path.read_text(encoding="utf8"))
            if saved["fields"] != compiled:
                raise RuntimeError(f"installed CLI and API differ for {name}")
            replay = json.loads(invoke(python,"-m","os_physics.project",path))
            if not replay["within"]:
                raise RuntimeError(f"replay failed for {name}")
            print(json.dumps(dict(case=name,revision=revision,readings=replay["readings"])),flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save",type=Path,help="new directory for replayable projects")
    parser.add_argument("--case",choices=CASES,action="append")
    args = parser.parse_args()
    check(args.save,list(dict.fromkeys(args.case or CASES)))

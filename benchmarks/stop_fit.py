"""Identify an angled support from synthetic compression readings."""
import argparse
import json
from pathlib import Path

from os_physics import solve


def case(start_um=1.1):
    template = json.loads((Path(__file__).parents[1]/"examples/stop.json").read_text())
    template["parts"]["bar"]["shape"] = [1,1,1]
    template["anchors"]["grid"].pop("window_m")
    template["order"] = 1
    experiments = []
    for rise in (6,10,8,3):
        template["thermal"]["fixed_K"] = dict(left=300+rise,right=300+rise)
        model = solve(template)["case"]
        # Reference from projected axial compliance, independent of FE.
        force = -max(0.,.24e-6*rise-1e-6)/(1/5e8+.6**2/3.5e8)
        row = dict(path="structure/stop_resultants/0/normal_force_N",value=force,sigma=1.)
        if rise == 8:
            row = dict(path="structure/stop_resultants/0/moment_Nm/2",value=.013*force,sigma=.01)
        experiments.append(dict(name=f"rise{rise}",model=model,holdout=rise in (8,3),
                                bindings={"structure/stops/0/gap_m":"clearance",
                                          "structure/stops/0/stiffness_N_m3":"stiffness"},
                                observations=[row]))
    return dict(source="synthetic axial compliance, assumed independent noise",
                initial=dict(clearance=start_um*1e-6,stiffness=4e12),
                experiments=experiments, diagnose_null=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start-um",type=float,default=1.1)
    parser.add_argument("--retry-um",type=float,nargs="+")
    args = parser.parse_args()
    study = case(args.start_um)
    if args.retry_um:
        study["additional_starts"] = [dict(clearance=g*1e-6) for g in args.retry_um]
    print(json.dumps(study))

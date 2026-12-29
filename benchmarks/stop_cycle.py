"""Compare common and differential end-temperature errors at stop engagement."""
import argparse
import json
from pathlib import Path

from os_physics import solve


def cycle(left_error_K, right_error_K):
    case = json.loads((Path(__file__).parents[1]/"examples/stop.json").read_text())
    # One axial cell puts every thermal vertex on a prescribed end.
    # P2 mechanics represents the quadratic extension for linear T(x).
    case["parts"]["bar"]["shape"][0] = 1
    case["anchors"]["grid"].pop("window_m")
    temperature = [300,304,310,304,300]
    def readings(bias):
        return [temperature[0]]+[t+bias for t in temperature[1:]]
    case["thermal"].update(times_s=[0,10,20,30,40],initial_K=300,
                           capacity_J_m3K={"metal":1e6},snapshot_indices=list(range(5)),
                           fixed_K=dict(left=readings(left_error_K),right=readings(right_error_K)))
    return case


def check(left, right):
    case = cycle(left,right)
    ends = case["thermal"]["fixed_K"]
    rows = solve(case)["anchors"]["right"]["stop_history"]
    for row,a,b in zip(rows,ends["left"],ends["right"]):
        travel = .6*2e-5*.02*((a+b)/2-300)
        load = max(0.,travel-1e-6)/(1/5e8+.6**2/3.5e8)
        if abs(row["normal_force_N"]+load)>1e-7 or abs(row["energy_J"]-load**2/1e9)>1e-12:
            raise ArithmeticError("check end temperatures, support stiffness and gap")
    return dict(errors_K=[left,right],normal_N=[r["normal_force_N"] for r in rows],
                interval_work_J=[r["interval_work_on_solid_J"] for r in rows])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",type=float,nargs=2,metavar=("LEFT_K","RIGHT_K"))
    args = parser.parse_args()
    print(json.dumps(cycle(*args.emit) if args.emit else
                     [check(*pair) for pair in [(0,0),(.25,.25),(.25,-.25),(-.25,-.25)]]))

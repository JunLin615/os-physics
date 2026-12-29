"""Compare guide angles under a discrete shared alignment error."""
import argparse
import json
from math import cos, radians, sin
from pathlib import Path

from os_physics import solve


def fixture(angle_deg):
    model = json.loads((Path(__file__).parents[1]/"examples/guided.json").read_text())
    a = radians(angle_deg)
    model["anchors"]["right"]["roller"]["normal"] = [cos(a),sin(a),0]
    return model


def compare():
    for nominal in (30,60):
        samples = []
        for error,weight in ((-5,.25),(0,.5),(5,.25)):
            case = fixture(nominal+error)
            result = solve(case)["anchors"]["right"]
            guide = result["roller_resultant"]
            load = guide["normal_force_N"]
            stop = result["reaction_N"][1]
            a = radians(nominal+error)
            # Independent axial equilibrium of this fully restrained nu=0 bar.
            compression = 70e9*2e-5*10*1e-4
            residual = max(abs(load+compression/cos(a)),abs(stop-compression*sin(a)/cos(a)))
            if residual > 1e-6:
                raise ArithmeticError("guided bar equilibrium failed")
            samples.append(dict(error_deg=error,weight=weight,guide_N=load,stop_N=stop,
                                check_N=residual))
        yield dict(nominal_deg=nominal,samples=samples,
                   probability_above_2500_N=sum(row["weight"] for row in samples
                                                if abs(row["stop_N"])>2500))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",type=float,metavar="ANGLE_DEG")
    args = parser.parse_args()
    if args.emit is None:
        print(json.dumps(list(compare())))
    else:
        print(json.dumps(fixture(args.emit)))

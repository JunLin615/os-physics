"""Synthetic unloading and oblique closure with known constant-rate paths."""
import argparse
import json
from os_physics import solve

if __package__:
    from .friction_heat import stroke
else:
    from friction_heat import stroke


def path(mode, count, rule="endpoint"):
    if mode not in ("release", "closure") or type(count) is not int or count < 1:
        raise ValueError("choose release or closure and a positive interval count")
    model = stroke(1.)
    model["metadata"].update(source="synthetic linear pressure ramp", mode=mode, intervals=count)
    steps = []
    for i in range(count+1):
        t = i/count
        # x+ is outward. The initial preload disappears at +1 micrometre.
        x, y = (t, 3.) if mode == "release" else (2*(1-t), 10*t)
        steps.append(dict(support_m=[[x*1e-6, y*1e-6, 0.]]))
    model["thermal"]["times_s"] = [0.] + [1+i/count for i in range(count+1)]
    model["slip_rule"] = rule
    model["steps"] = steps
    return model


def compare(mode, count, rule="endpoint"):
    steps = solve(path(mode, count, rule))["history"]
    exact = 4.5e-6 if mode == "release" else 3e-6
    energy = [s["resultants"][0]["shear_elastic_J"] for s in steps]
    work = sum(sum(s["slip_work_J"]) for s in steps[1:])
    return dict(mode=mode, intervals=count, exact_J=exact, slip_work_J=work,
                error_J=work-exact, stored_change_J=energy[-1]-energy[0],
                input_J=sum(s["input_J"] for s in steps[1:]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", choices=["release", "closure"])
    parser.add_argument("--count", type=int, default=4)
    parser.add_argument("--rule", choices=["linear", "endpoint"], default="endpoint")
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(path(args.emit, args.count, args.rule)))
    else:
        for mode in ("release", "closure"):
            for n in (1, 2, 3, 4, 8, 16):
                if args.rule == "linear" and mode == "closure" and n % 2:
                    continue
                print(json.dumps(compare(mode, n, args.rule)))

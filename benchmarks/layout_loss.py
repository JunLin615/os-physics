"""Size a redundant array with a bounded search and known missing channel."""
import argparse
import json

from os_physics.modal_design import solve
if __package__:
    from .ringdown_bias import case
else:
    from ringdown_bias import case


def search():
    model = case()
    model["redundancy"] = dict(candidates=list(model["channels"]), count=4, max_layouts=70)
    return model


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    parser.add_argument("--joint", type=int, choices=(4, 5, 6), help="apply bias budget to N sensors")
    args = parser.parse_args()
    data = search()
    if args.joint:
        data["omitted_ratio"] = .1
        data["redundancy"].update(count=args.joint, max_joint_gain=.5)
    if args.emit:
        print(json.dumps(data))
    else:
        print(json.dumps(solve(**data)["redundancy"]))

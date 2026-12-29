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
    if parser.parse_args().emit:
        print(json.dumps(search()))
    else:
        print(json.dumps(solve(**search())["redundancy"]))

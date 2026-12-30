"""Discard open travel and resolve the initial growth of the friction bound."""
import json

from .shoe_strip_withdraw import compare


if __name__ == "__main__":
    for steps in (1, 2, 4, 8):
        for dry in (True, False):
            print(json.dumps(compare(steps=steps, dry_return=dry, entry=True), allow_nan=False))

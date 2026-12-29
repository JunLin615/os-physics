"""Synthetic moving conductance versus an insulated friction interface."""
import argparse
import json

import numpy as np

from sliding_drive import driven
from os_physics import solve


def exchanging(n):
    return dict(driven(n), contact_W_K=[.01, .02])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    if parser.parse_args().emit:
        print(json.dumps(exchanging(32)))
    else:
        print("steps_per_leg  B_outer_change_at_turn_mK  extra_A_final_mJ  imbalance_J")
        for n in (1, 8, 32, 128):
            r = solve(exchanging(n))
            cold = solve(driven(n))
            change = np.array(r["thermal"]["history_K"])-cold["thermal"]["history_K"]
            print(n, change[n, -1]*1e3, .01*sum(change[-1, :2])*1e3,
                  sum(row["imbalance_J"] for row in r["thermal"]["intervals"]))

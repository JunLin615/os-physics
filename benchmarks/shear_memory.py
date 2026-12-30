"""Two equal-area pads per side. Exchange the B pads during separation."""
import json

from os_physics.shear_memory import pair_step


def compare(swap, gap_s=.00025):
    k, tau = (2e12, 1e12), .001
    states = []
    for travel in (1.5e-6, -1.5e-6):
        load = pair_step([0., 0.], k, tau, .002, travel, 2e6)
        gap = pair_step(load["extension_m"], k, tau, gap_s, 0., None)
        states.append(gap["extension_m"])
    rows = []
    for i, sign in enumerate((-1, 1)):
        initial = [states[i][0], states[1-i if swap else i][1]]
        rows.append(pair_step(initial, k, tau, .006, sign*1.5e-6, 3e5))
    return dict(swap=swap, gap_s=gap_s, first=rows[0],
                mean_friction_J_m2=sum(r["friction_J_m2"] for r in rows)/2,
                mean_bulk_J_m2=sum(sum(r["viscous_J_m2"]) for r in rows)/2)


if __name__ == "__main__":
    for gap in (.00025, .001, .005):
        for swap in (False, True):
            print(json.dumps(compare(swap, gap), allow_nan=False))

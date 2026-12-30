"""Equal opposite preparation, optional delayed exchange of two pads."""
import json

from os_physics.shear_memory import pair_history


def compare(delay_s=0., gap_s=.00025):
    """Exchange after a prescribed fraction of the constant-speed return."""
    if not 0 <= delay_s <= .006:
        raise ValueError("exchange outside return")

    def stage(duration, travel, cap, swap=False):
        return dict(duration_s=duration, travel_m=[travel, -travel], cap_Pa=[cap, cap],
                    partner=[1, 0] if swap else [0, 1])

    stages = [stage(.002, 1.5e-6, 2e6), stage(gap_s, 0., None)]
    if delay_s:
        stages.append(stage(delay_s, -1.5e-6*(delay_s/.006), 3e5))
    if delay_s < .006:
        stages.append(stage(.006-delay_s, -1.5e-6*((.006-delay_s)/.006), 3e5, True))
    r = pair_history([[0.]*2]*2, [[2e12]*2, [1e12]*2], .001, stages)
    rows = r["intervals"][2:]
    return dict(delay_s=delay_s, gap_s=gap_s, mean_residual_J_m2=r["mean_residual_J_m2"],
                return_friction_J_m2=sum(t["mean_friction_J_m2"] for t in rows),
                return_bulk_J_m2=sum(t["mean_bulk_J_m2"] for t in rows))


if __name__ == "__main__":
    for t in (0., .0001, .0005, .001, .003, .006):
        print(json.dumps(compare(t), allow_nan=False))

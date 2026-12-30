"""Eliminate the series spring exactly for one uniform sliding patch."""
import json

import numpy as np

from .shoe_stroke_history import history


def equivalent(signed_Pa, area_m2, commands_m, times_s, drive_N_m, *, kt_Pa_m=1e12, mu=.2):
    """Affine signed pressure and command on each segment, relaxed start."""
    if not all(0 < v < np.inf for v in (area_m2, drive_N_m, kt_Pa_m)):
        raise ValueError("positive finite area and stiffnesses required")
    # A common force acts in the drive and patch springs. During
    # separation it vanishes and both springs reset to zero extension.
    k = 1/(1/kt_Pa_m+area_m2/drive_N_m)
    row = history(np.asarray(signed_Pa)[:, None], [area_m2], commands_m,
                  times_s, kt_Pa_m=k, mu=mu)
    previous = stored = 0.
    for step, command in zip(row["steps"], commands_m[1:]):
        force = -step["reaction_N"]
        spring = force**2/(2*drive_N_m)
        step.update(command_m=float(command), position_m=float(command-force/drive_N_m),
                    drive_work_J=step["work_J"], work_J=step["work_J"]-spring+previous,
                    spring_J=spring, stored_J=force**2/(2*kt_Pa_m*area_m2))
        step["residual_J"] = step["work_J"]-step["dissipated_J"]-(step["stored_J"]-stored)
        previous, stored = spring, step["stored_J"]
    row["max_abs_residual_J"] = max(abs(s["residual_J"]) for s in row["steps"])
    return row


def compare(counts=(1, 2, 4, 8, 16, 32)):
    # Hold enough pressure to stay elastic, then switch the sign
    # of the signed pressure at fixed command and drive on recontact.
    p = [5e6, 5e6, -5e6, 5e6]
    d = [0., 1e-6, 1e-6, 4e-6]
    t = [0., .001, .002, .003]
    area = 1e-4
    drive = 1e8
    ref = equivalent(p, area, d, t, drive)
    rows = []
    for n in counts:
        grid = np.linspace(0., t[-1], 3*n+1)
        trial = history(np.interp(grid, t, p)[:, None], [area], np.interp(grid, t, d),
                        grid, drive_N_m=drive)
        rows.append(dict(intervals_per_segment=n, dissipated_J=trial["dissipated_J"],
                         sliding_m2_s=trial["sliding_m2_s"],
                         end_position_m=trial["steps"][-1]["position_m"],
                         max_abs_residual_J=trial["max_abs_residual_J"]))
    return dict(equivalent=ref, trials=rows)


if __name__ == "__main__":
    print(json.dumps(compare(), allow_nan=False))

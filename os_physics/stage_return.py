"""Projected finite-cycle state transition of a coupled stage and P1 mount."""
import argparse
import json
from pathlib import Path

import numpy as np

from . import project
from .stage_cycle_response import _trajectory, _case


def _field(path):
    for initial, output, variables in [
        ("stage/motion/initial/", "stage/", ("pose_m_rad","velocity_m_rad_s")),
        ("mount/initial/", "solid/", ("relative_m","velocity_m_s"))]:
        if path.startswith(initial):
            suffix = path[len(initial):]
            key, *indices = suffix.split("/")
            if key in variables and len(indices)==2 and all(i.isdecimal() for i in indices):
                return output+suffix
    raise ValueError("select individual initial pose, displacement or velocity coordinates")


def solve(*, job, cycles, scales, epsilon):
    """Perturb each physical initial coordinate once, then carry all state forward."""
    if type(cycles) is not int or cycles < 1 or not 0 < epsilon < np.inf:
        raise ValueError("give positive cycles and epsilon")
    if not scales or any(not 0 < value < np.inf for value in scales.values()):
        raise ValueError("give positive finite coordinate scales")
    if {"budget","checkpoint"} & job.keys():
        raise ValueError("use a fresh complete coupled job")
    fields = [_field(k) for k in scales]
    if len(set(fields)) != len(fields):
        raise ValueError("duplicate coordinates")
    units = np.array(list(scales.values()))

    def run(seed, size):
        case, ends, count = _case(job,cycles,seed,size)
        rows = _trajectory(case,ends,count,fields)[0]
        sample = np.array([[row["values"][f] for f in fields]
                           for row in rows if row["phase"] == count])
        sequence = [[event[0] for event in row["events"]] for row in rows]
        return sample/units, sequence, count

    nominal, order, count = run({},0.)
    matched = np.ones(len(order),bool)
    left, right = [], []
    for path, scale in scales.items():
        low, minus, _ = run({path:scale},-epsilon)
        high, plus, _ = run({path:scale},epsilon)
        matched &= [a==b==c for a,b,c in zip(minus, order, plus, strict=True)]
        left.append((nominal-low)/epsilon)
        right.append((high-nominal)/epsilon)
    history = np.logical_and.accumulate(matched)[count-1::count]
    outputs = []
    for cycle,(a,b,ok) in enumerate(zip(np.stack(left,-1),np.stack(right,-1),history),1):
        matrix = (a+b)/2
        row = dict(cycle=cycle, matched_event_history=bool(ok),
                   scaled_state=nominal[cycle-1].tolist(),
                   forward=b.tolist(),backward=a.tolist(),
                   directional_split=float(np.linalg.norm(a-b,2)), transition=None)
        if ok:
            values = np.linalg.eigvals(matrix)
            gain = float(np.linalg.norm(matrix,2))
            row.update(transition=matrix.tolist(), eigenvalues=[[v.real.item(),v.imag.item()] for v in values],
                       spectral_radius=float(max(abs(values))), max_gain=gain,
                       gain_per_cycle=gain**(1/cycle))
        outputs.append(row)
    return dict(fields=fields, scales=units.tolist(), epsilon=epsilon, samples=outputs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    print(json.dumps(solve(**project.loads(parser.parse_args().job.read_text())), allow_nan=False))

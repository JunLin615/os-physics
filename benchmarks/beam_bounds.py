"""Check the per-ray scalar thermal endpoints against exact-input witnesses."""
from fractions import Fraction as Q
import json
import sys

from os_physics import solve
from os_physics.pulse_reference import scalar_pulse, outward_range


def classify(reported, bracket):
    lo,hi = map(Q,reported)
    a,b = bracket
    if hi < a or lo > b:
        return "miss"
    if lo <= a and b <= hi:
        return "covered"
    return "unresolved"


def check(case):
    segment, = case["segments"]
    initial = case["initial_rise_K"]
    c,k = case["capacity_J_K"],segment["conductance_W_K"]
    pulses = segment["impulses_J"]
    result = solve(case)["history"][0]
    if (any(initial) or any(x for matrix in (c,k) for i,row in enumerate(matrix)
                           for j,x in enumerate(row) if i != j)):
        raise ValueError("expected initially cold independent nodes")
    rows = []
    for i in range(len(initial)):
        events = [j for j,pulse in enumerate(pulses) if pulse[i]]
        if not events:
            continue
        j, = events
        witnesses = scalar_pulse(c[i][i],k[i][i],pulses[j][i],segment["duration_s"],
                                 segment["support_s"][j],segment["offsets_s"][j],
                                 segment["max_rate_per_s"][j])
        for key,reported in (("end_K","end_range_K"),("integral_K_s","integral_range_K_s")):
            for name,witness in witnesses.items():
                span = result[reported][i]
                exact = witness[key]
                rows.append(dict(node=i,field=key,pulse=name,status=classify(span,exact),
                                 reported=span,outward=outward_range(witnesses,key),reference=float(sum(exact)/2),
                                 lower_margin=float(exact[0]-Q(span[0])),
                                 upper_margin=float(Q(span[1])-exact[1])))
    return rows


if __name__ == "__main__":
    print(json.dumps(check(json.load(sys.stdin)),allow_nan=False))

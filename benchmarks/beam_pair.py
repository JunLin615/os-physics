"""Compare cold two-node signed readings with shared or independent illumination."""
from fractions import Fraction as Q
import json
import sys

from os_physics import solve
from os_physics.pulse_reference import mode_reference, pair_reference


def compare(events, bath, link, shared):
    source, = events["segments"]
    c = .002
    if source["duration_s"] != 1 or any(events["initial_rise_K"]):
        raise ValueError("expected the cold one-second beam example")
    first,second = source["impulses_J"]
    if any(first[1:]) or any(second[:1]+second[2:]):
        raise ValueError("use separate rays at nodes zero and one")
    inputs = {k:source[k] for k in ("duration_s","offsets_s","support_s","max_rate_per_s")}
    inputs["impulses_J"] = [first[:2],second[:2]]
    ref = pair_reference(c,bath,link,shared=shared,**inputs)
    labels = dict(waveform_panels=32,waveform_ids=[["a","a" if shared else "b"]])
    channels = dict(end_difference_K=dict(end=[[1,-1]],**labels),
                    integral_difference_K_s=dict(integral_per_s=[[1,-1]],**labels),
                    stored_J=dict(end=[[c,c]],**labels))
    # Numerical channels are rescaled here by one second or one J/K.
    segment = dict(**inputs,conductance_W_K=[[bath+link,-link],[-link,bath+link]])
    if Q(bath+link) != Q(bath)+Q(link):
        raise ValueError("rounded diagonal changes the comparison")
    case = dict(kind="thermal_pulses",capacity_J_K=[[c,0],[0,c]],initial_rise_K=[0,0],
                segments=[segment],readouts=channels)
    def mode(weights):
        return mode_reference(case["capacity_J_K"], segment["conductance_W_K"],
                              case["initial_rise_K"], **inputs, weights=weights, shared=shared)
    if mode([1,1])["end_J"] != ref["stored_J"]:
        raise ArithmeticError("storage projection mismatch")
    difference = mode([1,-1])
    for key,field in (("end_J","end_difference_K"),("integral_J_s","integral_difference_K_s")):
        for op in ("minimum","maximum"):
            if difference[key][op] != tuple(Q(c)*v for v in ref[field][op]):
                raise ArithmeticError("difference projection mismatch")
    result = solve(case)["readouts"]
    for name,row in ref.items():
        lo,hi = result[name]["waveform_range_K"]
        row["floating"] = lo,hi
        row["miss"] = [Q(lo)>row["minimum"][1],Q(hi)<row["maximum"][0]]
    return dict(bath_W_K=bath,link_W_K=link,shared=shared,reference=ref)


if __name__ == "__main__":
    events = json.load(sys.stdin)
    print(json.dumps([compare(events,b,h,s) for b,h in ((.004,0),(.004,.002),(0,.002))
                      for s in (False,True)],allow_nan=False,default=float))

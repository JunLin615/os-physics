"""Reverse the temperature gradient under a prescribed tilted shoe."""
import json
if __package__:
    from .stop_patch import case
else:
    from stop_patch import case


def pulse():
    data = case()
    part = data.pop("model")
    data["stop"] = data.pop("anchor")
    part["thermal"].update(times_s=[0,1,2],initial_K=300,capacity_J_m3K=dict(metal=1e6),
                           fixed_K=dict(cold=[300,300,310],warm=[300,310,300]),
                           stop_feedback=data)
    return part


if __name__=="__main__":
    print(json.dumps(pulse()))

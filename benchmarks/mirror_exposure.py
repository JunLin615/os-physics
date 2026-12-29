"""Reverse a through-thickness gradient across the exposure."""
import json

if __package__:
    from .mirror_beam import model
else:
    from mirror_beam import model


def cycle():
    case = model(12)
    case["parts"]["plate"]["shape"][-1] = 1
    case["thermal"].update(times_s=[0,1,2,3],initial_K=300,
                           capacity_J_m3K=dict(glass=1e6),snapshot_indices=[0,1,2,3],
                           fixed_K=dict(base=300,full=[300,310,290,300]))
    case["mirrors"]["left"]["exposures_s"] = [[1,2],[1,1.5],[.5,2.5]]
    return case


if __name__ == "__main__":
    print(json.dumps(cycle()))

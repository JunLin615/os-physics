"""One load threshold crossed on both sides of a triangular heat pulse."""
import json

if __package__:
    from .stop_cycle import cycle
else:
    from stop_cycle import cycle


def model():
    case = cycle(0,0)
    case["order"] = 1
    case["parts"]["bar"]["shape"] = [1,1,1]
    thermal = case["thermal"]
    thermal.update(times_s=[0,10,20],snapshot_indices=[0,2],
                   fixed_K=dict(left=[300,310,300],right=[300,310,300]),
                   stop_crossings=dict(readout=dict(stop="right",compression_N=100,tolerance_s=.001)))
    return case


if __name__ == "__main__":
    print(json.dumps(model()))

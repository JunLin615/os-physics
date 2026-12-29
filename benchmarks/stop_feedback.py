"""Heat pulse with an isothermal end shoe and force-dependent cooling."""
import json

if __package__:
    from .stop_bath import case
else:
    from stop_bath import case


def pulse():
    inputs = case()
    model = inputs.pop("model")
    inputs["stop"] = inputs.pop("anchor")
    model["thermal"].update(stop_feedback=inputs,isothermal_groups=["right"],
                            capacity_J_m3K={"metal":1e6},initial_K=300,
                            times_s=[0,20,40,60],fixed_K={"left":[300,310,310,300]},
                            snapshot_indices=[1,2,3])
    return model


if __name__=="__main__":
    print(json.dumps(pulse()))

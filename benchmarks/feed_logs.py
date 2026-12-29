"""Two synthetic asynchronous inlet logs and a common temperature-controlled outlet."""
import json
from pathlib import Path

from benchmarks.fluid_audit import fluid


def study(biased=False):
    model = json.loads((Path(__file__).parents[1]/"examples/fluid_mixer.json").read_text())
    stream = model["coolant_streams"][0]
    stream["fluid"] = fluid(1)
    model.update(fixed_K={"0":310},initial_K=[310],times_s=[0,.5,1,1.5,2])
    feeds = {}
    for i,branch in enumerate(stream["feeds"]):
        # True cold rate 1+t and warm rate 3-t g/s. Use midpoint rates in the model.
        times = [0,.4,2] if i else [0,.1,1.5,2]
        def rate(t):
            return 3-t if i else 1+t
        branch["mass_rate_kg_s"] = [.001*rate(t+.25) for t in model["times_s"][:-1]]
        base = dict(source="synthetic",time_column="s",value_column="v",seconds_per_tick=1,
                    clock_offset_s=0,zero_raw=0)
        t = branch["inlet_K"]
        inlet = dict(base,raw_unit="K",K_per_unit=1,csv_text=f"s,v\n0,{t}\n2,{t}")
        meter = dict(base,raw_unit="g/s",kg_s_per_unit=.001,
                     csv_text="s,v\n"+"".join(f"{s},{rate(s)}\n" for s in times))
        if biased:
            # Equal and opposite transport errors despite excess mass in both channels.
            meter["zero_raw"] = -1/(11.5 if i else 10.5)
        feeds[branch["source"]] = dict(inlet=inlet,rate=meter)
    outlet = dict(base,raw_unit="K",K_per_unit=1,csv_text="s,v\n0,310\n.7,310\n2,310")
    return dict(model=model,times_s=[0,1,2],aggregate_model=True,outlet=outlet,
                feeds=feeds,fluid=fluid(1),fluid_study=dict(source="synthetic common gain",
                    samples=[dict(probability=.5,fluid=fluid(f)) for f in (.98,1.02)]))


if __name__=="__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--biased",action="store_true")
    print(json.dumps(study(parser.parse_args().biased)))

"""Near-zero net heat from two oppositely signed feed contributions."""
import argparse
import json

from benchmarks.meter_joint import case as original


def case(mode="both"):
    data = original()
    data["feeds"]["cold supply"]["rate"]["kg_s_per_unit"] = .001
    data["feeds"]["warm supply"]["rate"]["kg_s_per_unit"] = .001
    data["outlet"]["csv_text"] = "s,v\n0,310.455\n.7,310.455\n2,310.455"
    data["model"].update(fixed_K={"0":310.455},initial_K=[310.455])
    data["times_s"] = [0,1,2]
    data["mass_balance"]["fit"]["holdout"] = []
    common = [-1,1] if mode in ("both","common") else [0]
    relative = [-.02,.02] if mode in ("both","relative") else [0]
    data["fluid_study"] = dict(source="synthetic shared offsets and outlet ramps",deadband_J=.001,
        samples=[dict(probability=1/(len(common)*len(relative)),fluid=data["fluid"],
                      probe_shifts=dict(common_K=c,outlet_K=[0,r]))
                 for c in common for r in relative])
    return data


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["both","common","relative","nominal"])
    print(json.dumps(case(parser.parse_args().mode)))

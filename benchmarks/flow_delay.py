"""Synthetic nonmonotone inlet rates with unknown gains and clock offsets."""
import json
from benchmarks.probe_direction import case as original


def case():
    data = original("nominal")
    data.pop("model")
    data.pop("aggregate_model")
    data["times_s"] = list(range(11))
    cold = [1,3,2,4,1,2,2,1,4,3,1]
    warm = [1,2,4,1,3,1,4,3,2,2,1]
    for feed,values,scale,offset,temp in zip(data["feeds"].values(),[cold,warm],
                                             [1.12,.91],[.04,-.06],[300,320]):
        feed["inlet"]["csv_text"] = f"s,v\n0,{temp}\n10,{temp}"
        padded = [values[0],*values,values[-1]]
        feed["rate"]["csv_text"] = "s,v\n"+"".join(
            f"{i-1-offset},{scale*v}\n" for i,v in enumerate(padded))
    data["outlet"]["csv_text"] = "s,v\n0,310.455\n10,310.455"
    audit = data["mass_balance"]
    audit["outlet_rate"]["csv_text"] = "s,v\n"+"".join(
        f"{i},{a+b}\n" for i,(a,b) in enumerate(zip(cold,warm)))
    audit["fit"] = dict(source="synthetic independent discharge interval errors",
                        sigma_kg=.00001,holdout=[8,9],
                        offset_bounds_s={name:[-.2,.2] for name in data["feeds"]})
    return data


if __name__=="__main__":
    print(json.dumps(case()))

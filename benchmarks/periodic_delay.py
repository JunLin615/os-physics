"""Periodic calibration, with optional nonperiodic validation pulse."""
import argparse
import json

from benchmarks.flow_delay import case as original


def case(pulse=True):
    data = original()
    data.pop("fluid_study")
    data["times_s"] = list(range(13))

    def cold(t):
        return 5 if pulse and t==10 else [1,3,2,2][t%4]

    def warm(t):
        return [3,1,2,3,1,2][t%6]

    for feed,rate,scale,offset,temp in zip(data["feeds"].values(),[cold,warm],
                                          [1.12,.91],[.04,-.06],[300,320]):
        feed["inlet"]["csv_text"] = f"s,v\n0,{temp}\n12,{temp}"
        feed["rate"]["csv_text"] = "s,v\n"+"".join(
            f"{i-offset},{scale*rate(i)}\n" for i in range(-5,15))
    data["outlet"]["csv_text"] = "s,v\n0,310.2\n12,310.2"
    audit = data["mass_balance"]
    audit["outlet_rate"]["csv_text"] = "s,v\n"+"".join(
        f"{i},{cold(i)+warm(i)}\n" for i in range(13))
    fit = audit["fit"]
    fit.update(holdout=[8,9,10,11],offset_bounds_s={"cold supply":[-.2,4.2],"warm supply":[-.2,.2]},
               search=dict(offset_starts_s=[{"cold supply":x,"warm supply":0} for x in [0,4]],
                           max_chi_square=10,max_holdout_rmse_kg=.00003,deadband_J=.001,
                           sigma_multiplier=2))
    return data


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--periodic",action="store_true")
    print(json.dumps(case(not parser.parse_args().periodic)))

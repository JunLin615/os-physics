"""Asynchronous synthetic feeds on a common two-second observation window."""
import argparse
import json

from benchmarks.probe_direction import case as original


def case(mode="both"):
    data = original("nominal")
    data.pop("model")
    data.pop("aggregate_model")
    for name,feed in data["feeds"].items():
        cold = name=="cold supply"
        feed["rate"]["csv_text"] = "s,v\n"+"".join(
            f"{t},{1+t if cold else 3-t}\n" for t in [-.1,.3 if cold else .8,2.1])
        feed["inlet"]["csv_text"] = "s,v\n"+"".join(
            f"{t},{(300 if cold else 320)+.1*(t-1)}\n" for t in [-.1,1.2,2.1])
    data["outlet"]["csv_text"] = "s,v\n-.1,310.345\n.7,310.425\n2.1,310.565"
    data["mass_balance"]["outlet_rate"]["csv_text"] = "s,v\n-.1,4\n.5,4\n1,4\n1.5,4\n2.1,4"
    rates = [-.005,.005] if mode in ("both","rate") else [0]
    temps = [-.025,.025] if mode in ("both","temperature") else [0]
    samples = []
    for shift in rates:
        for delay in temps:
            clocks = dict(feeds={"cold supply":dict(rate=dict(offset_s=shift))},
                          outlet=dict(offset_s=delay,drift_ppm=200,pivot_s=1),
                          outlet_rate=dict(drift_ppm=-150,pivot_s=1))
            samples.append(dict(probability=1/(len(rates)*len(temps)),fluid=data["fluid"],clocks=clocks))
    data["fluid_study"].update(source="synthetic timing scenarios",samples=samples)
    return data


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["rate","temperature","both"])
    print(json.dumps(case(parser.parse_args().mode)))

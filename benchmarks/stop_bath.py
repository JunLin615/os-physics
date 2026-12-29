"""Steady heat removal through the end stop of a synthetic coupon."""
import json
from pathlib import Path


def case():
    model = json.loads((Path(__file__).parents[1]/"examples/stop.json").read_text())
    model["parts"]["bar"]["shape"] = [1,1,1]
    model["anchors"]["grid"].pop("window_m")
    model["anchors"]["right"]["stop"]["gap_m"] = 1.6e-6
    del model["thermal"]["fixed_K"]["right"]
    return dict(model=model,anchor="right",source="synthetic linear patch coefficient",
                bath_K=300,background_W_m2K=100,slope_W_m2K_N=4,bracket_N=[0,400])


def heating(bracket):
    data = case()
    data["model"]["anchors"]["right"]["stop"]["gap_m"] = 2.6e-6
    data.update(bath_K=330,background_W_m2K=0,slope_W_m2K_N=10,bracket_N=bracket)
    return data


if __name__=="__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hot",type=float,nargs=2)
    parser.add_argument("--scan",action="store_true")
    args = parser.parse_args()
    data = heating(args.hot) if args.hot else case()
    if args.scan:
        data.update(interior_N=[1,100],differences=dict(load_N=.01,bath_K=.001))
    print(json.dumps(data))

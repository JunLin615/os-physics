"""Fit synthetic meter scale corrections with a separate discharge meter."""
import json
from benchmarks.feed_logs import study


def case():
    data = study()
    data["times_s"] = [0,.5,1,1.5,2]
    data["feeds"]["cold supply"]["rate"]["kg_s_per_unit"] *= 1.05
    data["feeds"]["warm supply"]["rate"]["kg_s_per_unit"] *= .95
    discharge = dict(data["feeds"]["cold supply"]["rate"],source="synthetic discharge reference",
                     kg_s_per_unit=.001,csv_text="s,v\n0,4\n.37,4\n2,4")
    data["mass_balance"] = dict(outlet_rate=discharge,
        fit=dict(source="synthetic independent interval mass errors",sigma_kg=.00001,holdout=[3]))
    return data


if __name__=="__main__":
    print(json.dumps(case()))

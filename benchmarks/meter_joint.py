"""Synthetic outlet samples shared by adjacent mass balances."""
import json
from benchmarks.meter_fit import case as original


def case():
    data = original()
    meter = data["mass_balance"]
    meter["outlet_rate"]["csv_text"] = "s,v\n0,4\n.5,4\n1,4\n1.5,4\n2,4"
    meter["fit"] = dict(source="synthetic 0.04 g/s independent sample errors",
                        sample_sigma_kg_s=.00004,holdout=[3])
    return data


if __name__=="__main__":
    print(json.dumps(case()))

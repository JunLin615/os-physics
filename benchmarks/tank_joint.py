"""Compare linearized flow covariance with complete perturbed meter and wall fits."""
import argparse
import json
import numpy as np
from benchmarks.tank_wall import case as original


def case():
    data = original()
    data["mass_balance"]["tank"]["wall"]["joint_uncertainty"] = True
    return data


def refits(scale=.01):
    from os_physics.calorimetry import solve
    data = case()
    fit = data["mass_balance"]["fit"]
    meter = data["mass_balance"]["outlet_rate"]
    head,*rows = meter["csv_text"].splitlines()
    times,values = np.array([line.split(",") for line in rows],float).T
    # Each training second receives one isolated mass perturbation.
    # Reconstruct a linear rate log using trapezoidal endpoint weights.
    columns = []
    data["mass_balance"]["tank"]["wall"]["joint_uncertainty"] = False
    for i in range(8):
        change = np.zeros(len(times))
        for j,dt in enumerate(np.diff(times)):
            delta = scale*fit["sigma_kg"] if j==i else 0
            change[j+1] = 2*delta/(dt*meter["kg_s_per_unit"])-change[j]
        pair = []
        for sign in (-1,1):
            meter["csv_text"] = head+"\n"+"".join(f"{t},{v}\n" for t,v in zip(times,values+sign*change))
            report = solve(**data)["mass_balance"]
            if report["fit"]["validated"]["indices"] != [0]:
                raise ValueError("perturbation changes delay selection")
            test = report["tank"]["attempts"][0]["ledger"]["test"]
            pair.append([test["raw_log_J"],test["meter_adjusted_J"],test["exported_J"]])
        columns.append((np.array(pair[1])-pair[0])/(2*scale))
    return np.array(columns).T@columns


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refit",action="store_true")
    if parser.parse_args().refit:
        print(json.dumps(refits().tolist()))
    else:
        print(json.dumps(case()))

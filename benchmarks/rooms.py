"""Public ten-minute room temperatures. Conditional one-day replay."""
import csv
from datetime import datetime
import json
from pathlib import Path
import numpy as np
from scipy.optimize import nnls
from os_physics.holdout import asynchronous


def study():
    with (Path(__file__).parent/"data/rooms/rooms.csv").open() as f:
        records = list(csv.DictReader(f))
    dates = [datetime.fromisoformat(row["date"]) for row in records]
    times = np.array([(d-dates[0]).total_seconds() for d in dates])
    if len(times) != 289 or not np.all(np.diff(times)==600):
        raise ValueError("expected two complete days")
    def temperature(key):
        return np.array([float(row[key])+273.15 for row in records])

    boundary = temperature("T6")
    histories, fixed, meters, rates = {}, {}, {}, {}
    for i,key in enumerate(("T1","T2")):
        y = temperature(key)
        # Backward Euler rates from day one only. Restart at the split.
        X = np.column_stack((boundary[1:145]-y[1:145],np.ones(144)))
        (g,q), _ = nnls(X,np.diff(y[:145])/600)
        rates[key] = dict(exchange_per_s=float(g),source_K_s=float(q))
        predicted = [float(y[144])]
        for outdoor in boundary[145:]:
            predicted.append(float((predicted[-1]+600*(g*outdoor+q))/(1+600*g)))
        histories[key] = dict(times_s=times[144:].tolist(),unit="K",values=predicted)
        fixed[key] = dict(histories[key],values=[predicted[0]]*len(predicted))
        for name,indices in (("all",range(145,289)),("staggered",range(145+i,289,2))):
            meters[key+"_"+name] = dict(unit="K",channel=key,
                readings=[[float(times[k]),float(times[k]),float(y[k])] for k in indices])
    return dict(rates=rates,model=asynchronous(histories,meters),persistence=asynchronous(fixed,meters))


if __name__ == "__main__":
    result = study()
    for kind in ("model","persistence"):
        result[kind] = {name:{k:v for k,v in row.items() if k!="rows"}
                        for name,row in result[kind].items()}
    print(json.dumps(result,allow_nan=False,indent=2))

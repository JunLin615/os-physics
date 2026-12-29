"""Which standards constrain drifting calorimeter gains?"""
import argparse
import json

import numpy as np

from os_physics.tank_scale import solve
from .tank_meter_drift import experiment


def case(standards=2):
    data, truth = experiment()
    fit = data["efficiency_fit"]
    data["source"] = "Synthetic bath ODE with independent power standards and changing drift"
    n = 0
    for i,(prefix,zero,slope,change,gain) in enumerate([
            ("",.16,.002,-.003,1.04), ("wall_",-.06,-.001,.004,.94)]):
        data["bounds"][prefix+"meter_gain"] = [.8,1.2]
        fit[prefix+"drift_breaks_s"] = [25.]
        times = fit[prefix+"meter_time_s"]
        rows = fit[prefix+"readings"]
        for row,t in zip(rows,times):
            row[2] += (gain-1)*(row[2]-zero-slope*t)+change*max(0.,t-25.)
        refs = [[0.,zero+slope*25.,.02]]
        times.append(25.)
        if i<standards:
            # 30 s lies on the second linear segment.
            power = [8.,1.][i]
            refs.append([power,gain*power+zero+slope*30.+change*5.,.02])
            times.append(30.)
        fit[prefix+"references_W"] = refs
        n += len(rows)+len(refs)
    fit["power_correlation"] = (.7*np.eye(n)+.3).tolist()
    return data,truth


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",action="store_true")
    if parser.parse_args().emit:
        print(json.dumps(case()[0],allow_nan=False))
    else:
        for count in range(3):
            data,truth = case(count)
            result = solve(**data)
            row = dict(standards=count,status=result["status"],rank=result["rank"])
            if result["status"]=="fitted":
                row.update(error_J=result["holdout"]["heat"]["total_exported_J"]-truth[-1,3],
                           gains=[result["parameters"][k] for k in ("meter_gain","wall_meter_gain")])
            else:
                row.update(termination=result["termination"],active_bounds=result["active_bounds"])
            print(json.dumps(row,allow_nan=False),flush=True)

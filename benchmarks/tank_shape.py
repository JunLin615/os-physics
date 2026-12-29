"""Screen opposing cp endpoint errors and replay an independent inlet pair."""
import argparse
import json

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.tank_joint import case as original


def case(tilt, floor=2.):
    data = original()
    data["fluid"].update(source="synthetic opposite endpoint shifts",
                         csv_text=f"T_K,cp_J_kgK\n290,{900*(1-tilt)}\n330,{1300*(1+tilt)}")
    data["mass_balance"]["tank"]["wall"]["capacity_bounds_J_K"][0] = floor
    return data


def replay(params, tilt, cold=300., warm=320.):
    """Reset to 310 K and integrate temperature directly with known feed rates."""
    a = [1,3,2,2]*2+[1,3,5,2,1,1,4,3,1]
    b = [3,1,2]*4+[3,4,1,2,3]
    cp310 = 1100+200*tilt
    slope = 10+55*tilt

    def h(t):
        return (cp310+.5*slope*(t-310))*(t-310)

    states = [[310.,310.,310.,0.]]
    for i in range(16):
        def rhs(u,state):
            liquid,wall,probe,_ = state
            qa = ((1-u)*a[i]+u*a[i+1])*(h(liquid)-h(cold))
            qb = ((1-u)*b[i]+u*b[i+1])*(h(liquid)-h(warm))
            export = .001*(qa+qb)
            exchange = params["conductance_W_K"]*(liquid-wall)
            cp = cp310+slope*(liquid-310)
            return [(-export-exchange)/(params["inventory_kg"]*cp),
                    exchange/params["capacity_J_K"],(liquid-probe)/params["response_s"],export]
        result = solve_ivp(rhs,[0,1],states[-1],rtol=1e-11,atol=1e-12)
        if not result.success:
            raise RuntimeError(result.message)
        states.append(result.y[:,-1])
    return np.array(states)


def screen(floor=2.):
    from os_physics.calorimetry import solve
    truth = replay(dict(inventory_kg=.008,capacity_J_K=6,conductance_W_K=2,response_s=.4),
                   0,295,325)
    rows = []
    for tilt in (-.02,0.,.02):
        fit = solve(**case(tilt,floor))["mass_balance"]["tank"]["attempts"][0]
        row = dict(tilt=tilt,status=fit["status"],chi_square=fit["chi_square"])
        rows.append(row)
        if fit["status"]!="fitted":
            row["diagnostic"] = fit.get("diagnostic")
            continue
        holdout = replay(fit,tilt,295,325)
        row.update(capacity_J_K=fit["capacity_J_K"],probe_test_rmse_K=fit["probe_test_rmse_K"],
                   new_probe_rmse_K=float(np.sqrt(np.mean((holdout[13:,2]-truth[13:,2])**2))),
                   new_export_error_J=float(holdout[-1,3]-truth[-1,3]))
        for key in ("test","total"):
            values = fit["ledger"][key]
            row[key] = dict(export_J=values["exported_J"],std_J=values["joint"]["std_J"][2])
    report = dict(capacity_floor_J_K=floor,rows=rows)
    if any(row["status"]!="fitted" for row in rows):
        return dict(report,status="incomplete_fits")
    # Synthetic two-point prior. Nominal is a control, with zero weight.
    for key in ("test","total"):
        left,right = rows[0][key],rows[-1][key]
        mean = .5*(left["export_J"]+right["export_J"])
        shape = .5*abs(left["export_J"]-right["export_J"])
        within = .5*(left["std_J"]**2+right["std_J"]**2)
        report[key] = dict(mean_J=mean,shape_std_J=shape,std_J=(within+shape**2)**.5)
    return dict(report,status="evaluated")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",type=float,help="fractional change at 330 K, reversed at 290 K")
    parser.add_argument("--floor",type=float,default=2.,help="wall capacity lower bound in J/K")
    args = parser.parse_args()
    print(json.dumps(screen(args.floor) if args.emit is None else case(args.emit,args.floor),indent=2))

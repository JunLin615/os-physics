"""Independent temperature-domain reference for a liquid, wall and probe."""
import argparse
import json
from scipy.integrate import solve_ivp

from benchmarks.tank_validation import case as original


def case(mode="both",samples_per_s=1):
    data = original()
    cold = [1,3,2,2]*2+[1,3,5,2,1,1,4,3,1]
    warm = [3,1,2]*4+[3,4,1,2,3]
    states = [[310.,310.,310.]]
    log = [(0,310.)]
    for i in range(16):
        def rhs(u,state):
            t,w,p = state
            x = t-300
            h = 1000*x+5*x*x
            a = (1-u)*cold[i]+u*cold[i+1]
            b = (1-u)*warm[i]+u*warm[i+1]
            q = 2*(t-w)
            return [(b*22000-(a+b)*h-1000*q)/(8*(1000+10*x)),q/6,(t-p)/.4]
        sol = solve_ivp(rhs,[0,1],states[-1],method="RK45",rtol=1e-12,atol=1e-12,dense_output=True)
        for j in range(1,samples_per_s+1):
            log.append((i+j/samples_per_s,float(sol.sol(j/samples_per_s)[2])))
        states.append(sol.y[:,-1].tolist())
    data["outlet"]["csv_text"] = "s,v\n"+"".join(f"{t},{p}\n" for t,p in log)
    wall = dict(capacity_bounds_J_K=[2,12],conductance_bounds_W_K=[.5,6],response_bounds_s=[.1,1])
    if mode!="dense":
        wall["probe_intervals"] = [1,4,7]
    if mode=="both":
        wall.update(wall_K=[z[1] for z in states[1:]],wall_sigma_K=.02,wall_intervals=[0,2,3,5,6])
    data["mass_balance"]["tank"].update(wall=wall,source="synthetic insulated vessel and probe")
    return data


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["both","dense","sparse"])
    parser.add_argument("--samples-per-s",type=int,default=1)
    args = parser.parse_args()
    if args.samples_per_s<1:
        parser.error("sample count must be positive")
    print(json.dumps(case(args.mode,args.samples_per_s)))

"""Compare assumed startup temperatures, fixed-temperature noise and cp uncertainty."""
import argparse
import json

from benchmarks.tank_joint import case as original


def case(component="liquid"):
    data = original()
    fields = ["liquid_K","wall_K","probe_K"] if component=="common" else [component+"_K"]
    data["mass_balance"]["tank"]["initial_study"] = dict(
        source="synthetic symmetric startup scenarios",
        samples=[dict(probability=.5,**{k:310+d for k in fields}) for d in (-.1,.1)])
    return data


def screen():
    from os_physics.calorimetry import solve
    for tag in ("nominal","scale","tilt","common","liquid","wall","probe"):
        data = original()
        if tag=="nominal":
            ledger = solve(**data)["mass_balance"]["tank"]["attempts"][0]["ledger"]
            print("nominal export and probe/wall noise SD (J), test then total")
            print([(ledger[k]["exported_J"],ledger[k]["thermal_parameter_std_J"])
                   for k in ("test","total")])
        elif tag in ("scale","tilt"):
            for sign in (-1,1):
                a = .02*sign
                cp = [900*(1+a if tag=="scale" else 1-a),1300*(1+a)]
                data["fluid"]["csv_text"] = f"T_K,cp_J_kgK\n290,{cp[0]}\n330,{cp[1]}"
                row = solve(**data)["mass_balance"]["tank"]["attempts"][0]
                print(tag,sign,row["status"],[row.get("ledger",{}).get(k,{}).get("exported_J")
                                            for k in ("test","total")])
        else:
            result = solve(**case(tag))["mass_balance"]["tank"]["attempts"][0]["initial_study"]
            for row in result["samples"]:
                print(tag,row["status"],[row.get(k,{}).get("exported_J") for k in ("test","total")])


def reference(row):
    """Independent temperature-domain dynamics and net transport in g and J."""
    from scipy.integrate import solve_ivp
    cold = [1,3,2,2]*2+[1,3,5,2,1,1,4,3,1]
    warm = [3,1,2]*4+[3,4,1,2,3]
    state = [row["liquid_K"],row["wall_K"],row["probe_K"],0.]
    for i in range(16):
        def rhs(t,y):
            x = y[0]-300
            a = (1-t)*cold[i]+t*cold[i+1]
            b = (1-t)*warm[i]+t*warm[i+1]
            q = ((a+b)*(1000*x+5*x*x)-22000*b)*.001
            wall = row["conductance_W_K"]*(y[0]-y[1])
            return [(-q-wall)/(row["inventory_kg"]*(1000+10*x)),wall/row["capacity_J_K"],
                    (y[0]-y[2])/row["response_s"],q]
        sol = solve_ivp(rhs,[0,1],state,rtol=1e-11,atol=1e-12)
        if not sol.success:
            raise RuntimeError(sol.message)
        state = sol.y[:,-1]
        if i==11:
            start = state[3]
    return [float(state[3]-start),float(state[3])]


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("component",nargs="?",default="liquid",choices=["liquid","wall","probe","common"])
    parser.add_argument("--screen",action="store_true")
    parser.add_argument("--verify",action="store_true")
    args = parser.parse_args()
    if args.screen:
        screen()
    elif args.verify:
        from os_physics.calorimetry import solve
        result = solve(**case(args.component))["mass_balance"]["tank"]["attempts"][0]["initial_study"]
        for row in result["samples"]:
            if row["status"]=="fitted":
                print("independent",reference(row),"model",[row[k]["exported_J"] for k in ("test","total")])
            else:
                print(row["status"])
    else:
        print(json.dumps(case(args.component)))

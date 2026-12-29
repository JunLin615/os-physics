"""Generate synthetic measurements by independent temperature integration."""
import argparse
import json

from scipy.integrate import solve_ivp

from benchmarks.tank_joint import case as original


def generate(leak=.04,ambient=300.):
    cold = [1,3,2,2]*2+[1,3,5,2,1,1,4,3,1]
    warm = [3,1,2]*4+[3,4,1,2,3]
    rows = [[310.,310.,310.,0.,0.]]
    for i in range(16):
        def rhs(u,y):
            x = y[0]-300
            a = (1-u)*cold[i]+u*cold[i+1]
            b = (1-u)*warm[i]+u*warm[i+1]
            export = .001*((a+b)*(1000*x+5*x*x)-22000*b)
            exchange = 2*(y[0]-y[1])
            loss = leak*(y[1]-ambient)
            return [(-export-exchange)/(.008*(1000+10*x)),(exchange-loss)/6,
                    (y[0]-y[2])/.4,export,loss]
        sol = solve_ivp(rhs,[0,1],rows[-1],rtol=1e-12,atol=1e-12)
        if not sol.success:
            raise RuntimeError(sol.message)
        rows.append(sol.y[:,-1].tolist())
    data = original()
    data["outlet"]["csv_text"] = "s,v\n"+"".join(f"{i},{r[2]}\n" for i,r in enumerate(rows))
    tank = data["mass_balance"]["tank"]
    tank["source"] = "synthetic stirred vessel with wall heat loss"
    tank["wall"].update(wall_K=[r[1] for r in rows[1:]],bath=dict(source="synthetic constant bath",
                        temperature_K=ambient,conductance_W_K=leak))
    return data,rows


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--leak",type=float,default=.04,help="wall-to-bath conductance in W/K")
    parser.add_argument("--omit",action="store_true",help="fit as insulated to the same measurements")
    args = parser.parse_args()
    data,_ = generate(args.leak)
    if args.omit:
        del data["mass_balance"]["tank"]["wall"]["bath"]
    print(json.dumps(data))

"""Independent ODE reference for a pulsed mixed tank and two shifted meters."""
import json
from scipy.integrate import solve_ivp

from benchmarks.periodic_delay import case as original


def case():
    data = original()
    data["times_s"] = list(range(17))
    cold = [1,3,2,2]*2+[1,3,5,2,1,1,4,3,1]
    warm = [3,1,2]*4+[3,4,1,2,3]
    for feed,values,scale,offset,temp in zip(data["feeds"].values(),[cold,warm],
                                             [1.12,.91],[.04,-.06],[300,320]):
        feed["inlet"]["csv_text"] = f"s,v\n0,{temp}\n16,{temp}"
        period = 4 if temp==300 else 3
        feed["rate"]["csv_text"] = "s,v\n"+"".join(
            f"{i-offset},{scale*(values[i%period] if i<0 else values[min(i,16)])}\n"
            for i in range(-5,18))
    audit = data["mass_balance"]
    audit["outlet_rate"]["csv_text"] = "s,v\n"+"".join(
        f"{i},{a+b}\n" for i,(a,b) in enumerate(zip(cold,warm)))
    audit["fit"]["search"]["test_intervals"] = [12,13,14,15]
    audit["tank"] = dict(source="synthetic 8 g tank",inventory_bounds_kg=[.002,.03],
                         initial_K=310,sigma_K=.02)
    temps = [310.]
    for i in range(16):
        def derivative(s,T):
            x = T[0]-300
            h = 1000*x+5*x*x
            a = cold[i]*(1-s)+cold[i+1]*s
            b = warm[i]*(1-s)+warm[i+1]*s
            return [(b*22000-(a+b)*h)/(8*(1000+10*x))]
        result = solve_ivp(derivative,[0,1],temps[-1:],method="DOP853",rtol=1e-12,atol=1e-12)
        temps.append(float(result.y[0,-1]))
    data["outlet"]["csv_text"] = "s,v\n"+"".join(f"{i},{T}\n" for i,T in enumerate(temps))
    return data


if __name__=="__main__":
    print(json.dumps(case()))

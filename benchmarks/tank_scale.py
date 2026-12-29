"""Recover imposed meter drift with independent temperature-based observations."""
import argparse
import json

import numpy as np
from scipy.integrate import solve_ivp


def observations(rates,ambient,power,wall_power=None):
    rows = [[310.,310.,310.,0.,0.]]
    for i,q in enumerate(power):
        wall_q = 0. if wall_power is None else wall_power[i]
        def rhs(u,y):
            x = y[0]-300
            a,b = (1-u)*rates[:,i]+u*rates[:,i+1]
            export = 1.03*((a+b)*(1000*x+5*x*x)-22000*b)
            exchange = 2*(y[0]-y[1])
            loss = .04*(y[1]-ambient)
            return [(q-export-exchange)/(.008*1.03*(1000+10*x)),(exchange-loss+wall_q)/6,
                    (y[0]-y[2])/.4,export,loss]
        sol = solve_ivp(rhs,[0,1],rows[-1],rtol=1e-12,atol=1e-12)
        if not sol.success:
            raise RuntimeError(sol.message)
        rows.append(sol.y[:,-1].tolist())
    return np.array(rows)


def case(heated=True,weighed=True):
    rates = .001*np.array([[1,3,2,2]*2+[1,3,5,2,1,1,4,3,1],[3,1,2]*4+[3,4,1,2,3]])
    shape = np.linspace(-1,1,17)
    true_rates = rates*1.02*1.04**shape
    runs = []
    for j,temp in enumerate((300.,320.,296.)):
        power = [8. if heated and (i+j)%6<3 else 0. for i in range(16)]
        rows = observations(true_rates,temp,power)
        runs.append(dict(bath_K=temp,heater_W=power,wall_K=rows[1:,1].tolist(),
                         probe_K=rows[1:,2].tolist()))
    bounds = dict(inventory_over_f_kg=[.002,.03],capacity_over_fk_J_K=[2.,12.],
                  exchange_over_fk_W_K=[.5,6.],response_s=[.1,1.],loss_over_fk_W_K=[.002,.2],
                  drift_gain=[.75,1.25])
    if heated:
        bounds["heat_scale_fk"] = [.8,1.3]
    return dict(source="synthetic independent temperature ODE, exact anchors when enabled",
                fluid=dict(source="synthetic nominal",csv_text="T_K,cp_J_kgK\n290,900\n330,1300\n"),
                times_s=list(range(17)),initial_K=310.,drift_shape=shape.tolist(),
                inlet_K=[300.,320.],rates_kg_s=rates.tolist(),sigma_K=[.02,.02],
                training=runs[:2],holdout=runs[-1],bounds=bounds,inventory_kg=.008 if weighed else None)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--unheated",action="store_true")
    parser.add_argument("--unweighed",action="store_true")
    parser.add_argument("--anchors",action="store_true",help="hypothetical joint mass and power factors")
    args = parser.parse_args()
    data = case(not args.unheated,not args.unweighed)
    if args.anchors:
        if args.unheated or args.unweighed:
            parser.error("--anchors requires both heat and weighing")
        data["anchor_scenarios"] = [[.5,.99,.96],[.5,1.01,1.]]
    print(json.dumps(data))

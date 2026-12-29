"""Joint systematic corrections to synthetic stirred vessel histories."""
import json

from benchmarks.tank_baths import case as baseline


def case():
    data = baseline()
    data.update(source="synthetic independent temperature ODE, hypothetical input corrections",
                bath_shifts_K=[[0,0,0],[0,0,0],[-.2,.2,0],[.2,-.2,0]],
                probabilities=[.25]*4)
    rows = [{},dict(rate_factors=[1.02]*2,
                    fluid=dict(source="synthetic cp x1.03",
                               csv_text="T_K,cp_J_kgK\n290,927\n330,1339\n"))]
    for sign in (1,-1):
        rows.append(dict(
            rate_factors=[1+.003*sign,1-.003*sign],
            initial_shifts_K=[[.01*sign,0,0],[0,-.01*sign,0],[.05*sign,-.02*sign,.03*sign]],
            fluid=dict(source=f"synthetic cp tilt {sign}",
                       csv_text=f"T_K,cp_J_kgK\n290,{900-5*sign}\n330,{1300+5*sign}\n")))
    return dict(data,input_corrections=rows)


if __name__=="__main__":
    print(json.dumps(case()))

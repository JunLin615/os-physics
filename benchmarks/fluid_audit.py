"""Synthetic step on a perfectly mixed liquid. Compare two independent grids."""
import argparse
import json
import math


def fluid(factor):
    return dict(source=f"synthetic cp scale {factor}",
                csv_text=f"T_K,cp_J_kgK\n290,{900*factor}\n330,{1300*factor}\n")


def study(samples, steps):
    def grid(n):
        return [i/n for i in range(2*n+1)]

    def channel(values, unit):
        return dict(source="synthetic step",raw_unit=unit,time_column="s",value_column="v",
                    seconds_per_tick=1,clock_offset_s=0,zero_raw=0,
                    csv_text="s,v\n"+"".join(f"{t},{y}\n" for t,y in values),
                    **{unit+"_per_unit":1})

    # h(T)-h(300) = 1000 x + 5 x² for x = T−300.
    # The exact enthalpy rise is 10500 (1−exp(−t)) J/kg.
    outlet = [(t,200+math.sqrt(10000+2100*(1-math.exp(-t)))) for t in grid(samples)]
    stream = dict(nodes=[0],source="synthetic tank",inventory_kg=[.001],
                  mass_rate_kg_s=.001,inlet_K=300,fluid=fluid(1))
    model = dict(kind="thermal",times_s=grid(steps),initial_K=[300],capacity_J_K=[0],
                 power_W=[10.5],coolant_streams=[stream])
    return dict(times_s=[0,1,2],inlet=channel([(0,300),(2,300)],"K"),
                rate=channel([(0,.001),(2,.001)],"kg_s"),outlet=channel(outlet,"K"),
                fluid=fluid(1),model=model,aggregate_model=True,
                fluid_study=dict(source="synthetic common gain",
                                 samples=[dict(probability=.5,fluid=fluid(f)) for f in (.98,1.02)]))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",type=int,nargs=2,metavar=("SAMPLES_PER_S","STEPS_PER_S"))
    args = parser.parse_args()
    if args.emit:
        if min(args.emit)<1:
            parser.error("use positive grid counts")
        print(json.dumps(study(*args.emit)))
    else:
        from os_physics.calorimetry import solve
        exact = 10.5*(1+math.exp(-2))
        print("samples/s steps/s log_error_J model_error_J residual_std_J")
        for a,b in [(1,1),(8,1),(8,8),(32,32)]:
            data = solve(**study(a,b))
            print(a,b,data["total_J"]-exact,sum(data["predicted_J"])-exact,
                  data["fluid_study"]["predicted_minus_log"]["total_std_J"])

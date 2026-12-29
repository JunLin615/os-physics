"""Tilted synthetic stop with prescribed end travel and transverse thermal gradient."""
import json
from pathlib import Path


def case():
    part = json.loads((Path(__file__).parents[1]/"examples/stop.json").read_text())
    part["parts"]["bar"]["shape"] = [1,1,1]
    def end(side,x):
        return dict(part="bar",face=side,displacement_m=[x,0,0])
    part["anchors"] = dict(cold=end("y-",0),warm=end("y+",1e-5),
                           shoe=dict(part="bar",face="x+",stop=dict(normal=[1,0,0],gap_m=5e-6,
                             stiffness_N_m3=5e12,subdivisions=1)))
    part["order"] = 1
    part["thermal"].update(fixed_K=dict(cold=300,warm=310),observe="shoe")
    part["source"] = "synthetic prescribed tilt and temperature gradient"
    return dict(model=part,anchor="shoe",source="synthetic conductance proportional to pressure",
                bath_K=300,background_W_m2K=0,slope_W_m2K_Pa=.0004,relaxation=1.)


if __name__=="__main__":
    print(json.dumps(case()))

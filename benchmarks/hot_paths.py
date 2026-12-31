"""Finite paraxial launch, automatic thermal returns and two fixed planes."""
import json
from facet_paths import example


def job():
    data = example()
    data.pop("rays")
    data.update(bundle=dict(center_m=[.0121,.0002,.0031],axes=[[0,1,0],[0,0,-1]],
        pitch_m=[2e-5,2e-5],gap_m=.0001,
        xy_sqrt_W=[[[[.005,0],[0,.005]],[[.005,0],[0,-.005]]]]*2),
        ray_budget=120,feedback=dict(iterations=8,tolerance_m=1e-14,tolerance_K=1e-8),
        receivers={name:dict(center_m=[x,0,.0031],axes=[[0,1,0],[0,0,1]],
                             shape=[1,1],pitch_m=[.04,.01])
                   for name,x in (("near",.04),("far",.06))})
    for station in data["stations"]:
        station.update(hot_jones=dict(range_K=[300,301],
            jones=[[[a*.95,b*.95] for a,b in row] for row in station["jones"]]))
    return data


if __name__=="__main__":
    print(json.dumps(job()))

"""Two partially reflecting cylindrical skins around a small source."""
import json
import numpy as np
from heated_pupil import scene,drum
from os_physics.facet_paths import _pairs

def example():
    packet,picks = scene(picks_only=True)
    stations = []
    for item,p in zip(packet["instances"],picks):
        station = drum(packet,item,p["pick"],0.,inputs=True)
        station["jones"] = _pairs(np.vstack([.8*np.eye(2),.5j*np.array([[0,1],[1,0]])]))
        stations.append(station)
    ray = dict(origin_m=[.012,.0002,.0031],direction=[-1,0,0],
               field_sqrt_W=[[0,0],[.01,0],[0,.01]])
    return dict(packet=packet,source="synthetic two-sheet relay",stations=stations,
                rays=[ray],wavelength_m=500e-9,max_hits=4,ray_budget=30,clearance_m=1e-9)

if __name__=="__main__":
    print(json.dumps(example()))

"""Which signed section powers identify the three principal conductivities?"""
import argparse
import json
import math

from os_physics import solve
from os_physics.identify import solve as fit


def study(transverse=True):
    mesh = solve(dict(kind="mesh",frame="bench",shape=[1]*3,size_m=[.01]*3))
    s = math.sqrt(.5)
    material = dict(axes=[[s,s,0],[-s,s,0],[0,0,1]],principal_W_mK=[5,5,5])
    sections = {name:dict(origin_m=[.004]*3,normal=axis,side="plus")
                for name,axis in zip("xyz",([1,0,0],[0,1,0],[0,0,1]))}
    structure = dict(frame="bench", nodes_m=mesh["nodes_m"],tetrahedra=mesh["tetrahedra"],
                     materials=[dict(E_Pa=7e10,nu=.23)],material_ids=[0]*6,
                     fixed=[3*i+j for i in mesh["node_sets"]["z-"] for j in range(3)])
    names = ["along","across","depth"]

    def run(name,gradient,readings,holdout=False):
        fixed = {str(i):300+sum(a*b for a,b in zip(point,gradient))
                 for i,point in enumerate(mesh["nodes_m"])}
        model = dict(kind="assembly",structure=structure,conductivity_W_mK=[material],
                     fixed_K=fixed,reference_K=300,absorption=None,triangles=[],
                     heat_sections=sections,observe=mesh["node_sets"]["z+"])
        return dict(name=name,holdout=holdout,model=model,
                    bindings={f"conductivity_W_mK/0/principal_W_mK/{i}":key for i,key in enumerate(names)},
                    observations=[dict(path=f"heat_sections/{axis}/net_W",value=value,sigma=.002)
                                  for axis,value in readings.items()])

    # The rotated target tensor has diagonal (6,6,4) and xy = +4 W/(m K).
    readings = dict(x=-.6,y=-.4) if transverse else dict(x=-.6)
    return dict(source="synthetic affine gradients with assumed independent 2 mW noise scale",
                initial=dict.fromkeys(names,5.), diagnose_null=True,
                experiments=[run("horizontal",[1000,0,0],readings),
                             run("vertical",[0,0,1000],dict(z=-.4)),
                             run("diagonal",[1000,1000,0],dict(x=-1.),True)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",choices=["axial","both"])
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(study(args.emit=="both")))
    else:
        for transverse in (False,True):
            r = fit(**study(transverse))
            print(json.dumps(dict(rank=r["rank"],estimates=r["estimates"],std=r["std"],
                                  holdout=r["holdout"][0])))

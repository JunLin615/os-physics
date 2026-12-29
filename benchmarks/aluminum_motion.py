"""Thermoelastic transfer from public aluminum correlations, synthetic restraint."""
import argparse
import json
from os_physics import solve
if __package__:
    from .aluminum import SOURCE
else:
    from aluminum import SOURCE


def properties(t):
    if not 18 < t <= 295:
        raise ValueError("use the common high-temperature polynomial interval")
    modulus = 1e9*(77.71221+.01030646*t-.0002924100*t**2+8.9936e-7*t**3-1.0709e-9*t**4)
    length = 1+1e-5*(-412.77-.30389*t+.0087696*t**2-9.9821e-6*t**3)
    return modulus, length


def table():
    rows = [",".join(map(str,(t,*properties(t)))) for t in range(80,121,5)]
    return dict(kind="material_table", source=SOURCE, nu=.33, reference_K=100,
                csv_text="T_K,E_Pa,length_ratio\n"+"\n".join(rows))


def case(t=117):
    fit = solve(table())["mechanics"]
    mesh = solve(dict(kind="mesh", shape=[2,1,1], size_m=[.08,.01,.01], frame="bench"))
    fixed = [3*i+j for j, axis in enumerate("xyz") for i in mesh["node_sets"][axis+"-"]]
    fixed += [3*i for i in mesh["node_sets"]["x+"]]
    return dict(kind="solid", frame="bench", nodes_m=mesh["nodes_m"], tetrahedra=mesh["tetrahedra"],
                materials=[fit["material"]], fixed=fixed, material_ids=[0]*len(mesh["tetrahedra"]),
                delta_K=[t-100]*len(mesh["nodes_m"]), metadata=dict(table=table(), t_K=t,
                                                                    end=mesh["node_sets"]["x+"]))


def compare(t):
    model = case(t)
    result = solve(model)
    actual = sum(result["reaction_N"][i][0] for i in model["metadata"]["end"])
    modulus, length = properties(t)
    exact = -1e-4*modulus*(length/properties(100)[1]-1)
    return dict(t_K=t, direct_N=exact, fitted_N=actual, difference_N=actual-exact)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", choices=["table","case"])
    arg = parser.parse_args().emit
    if arg:
        print(json.dumps(table() if arg=="table" else case()))
    else:
        for t in (83,100,117):
            print(compare(t))

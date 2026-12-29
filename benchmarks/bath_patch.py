"""How a point readout differs from a force-balanced patch under thermal strain."""
import argparse
import json

from os_physics import solve


def model(n, order, mirror, temperature, pressure):
    mesh = solve(dict(kind="mesh", frame="bench", shape=[n]*3, size_m=[.001]*3,
                      mirror_axes=mirror))
    faces = mesh["faces"]["z-"]
    cells = mesh["tetrahedra"]
    solid = dict(frame="bench", nodes_m=mesh["nodes_m"], tetrahedra=cells,
                 materials=[dict(E_Pa=70e9, nu=.25, alpha_per_K=2e-5)],
                 material_ids=[0]*len(cells), fixed=[], order=order,
                 foundations=[dict(faces=faces, normal_N_m3=2e12, tangent_N_m3=5e11)],
                 tractions=[[face, [pressure,0,-pressure]] for face in faces])
    return dict(kind="assembly", structure=solid, conductivity_W_mK=[6], triangles=faces,
                reference_K=300, observe=mesh["node_sets"]["z+"], fixed_K={},
                absorption=dict(frame="bench", source="dark", points_m=[[0,0,0]],
                                power_W=[0], total_W=0),
                thermal_baths=[dict(faces=faces, h_W_m2K=2.4e4, bath_K=temperature)])


def calibration():
    runs = []
    for name, temp, p, held in (("warm",305,40000,False), ("cool",297,-30000,True)):
        path = "structure/foundation_resultants/0/mean_displacement_m"
        runs.append(dict(name=name, model=model(1,2,"",temp,p), holdout=held,
                         bindings={"structure/foundations/0/normal_N_m3":"kn",
                                   "structure/foundations/0/tangent_N_m3":"kt"},
                         observations=[dict(path=path+"/0", value=p/5e11, sigma=1e-9),
                                       dict(path=path+"/2", value=-p/2e12, sigma=1e-9)]))
    return dict(source="Synthetic force balance, assumed 1 nm errors, no noise",
                initial=dict(kn=1e12, kt=1e12), experiments=runs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fit", action="store_true")
    if parser.parse_args().fit:
        print(json.dumps(calibration()))
    else:
        for n, mirror in ((1,""), (2,""), (2,"xyz")):
            for order in (1,2):
                result = solve(model(n,order,mirror,305,40000))["structure"]
                print(json.dumps(dict(n=n, mirror=mirror, order=order,
                                      corner_m=result["displacement_m"][0],
                                      patch=result["foundation_resultants"][0]["mean_displacement_m"])))

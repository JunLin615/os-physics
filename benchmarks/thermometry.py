"""Fixed off-centre thermometer on the synthetic two-layer reference."""
import json
import sys

if __package__:
    from .volume_compare import SAVED, thermal_case, BATH, K, AREA, ORIGIN
else:
    from volume_compare import SAVED, thermal_case, BATH, K, AREA, ORIGIN
from os_physics import solve


def instrument(packet, n):
    case, faces = thermal_case(packet, n)
    sensor = dict(faces=faces, frame="bench", tolerance_m=1e-14,
                  nodes_m=[[1e-9, 1e-9, 3e-8], [1e-9, 9e-9, 3e-8], [9e-9, 1e-9, 3e-8]],
                  triangles=[[0, 1, 2]], response=[0, 1, 3])
    case["thermometers"] = dict(corner=sensor)
    return case


def fit_case(packet, n):
    v = packet["result"]["volume"]
    exact = BATH + sum(w*(p[2]-ORIGIN[2]) for w, p in zip(v["power_W"], v["points_m"]))/(K*AREA)
    runs = []
    for held in (False, True):
        case = instrument(packet, n)
        if held:
            sensor = case["thermometers"]["corner"]
            sensor["nodes_m"] = [[-x, -y, z] for x, y, z in sensor["nodes_m"]]
        runs.append(dict(name="opposite" if held else "corner", model=case,
                         bindings={"conductivity_W_mK/0": "k"}, holdout=held,
                         observations=[dict(path="thermometers/corner/temperature_K",
                                            sigma=.005, value=exact)]))
    return dict(initial=dict(k=1.), experiments=runs,
                source="Synthetic 1D reference at opposite corners, assigned 5 mK uncertainty")


if __name__ == "__main__":
    packet = json.loads(SAVED.read_text().splitlines()[0])
    if "--fit" in sys.argv:
        print(json.dumps(fit_case(packet, int(sys.argv[sys.argv.index("--fit")+1]))))
    elif "--emit" in sys.argv:
        print(json.dumps(instrument(packet, 3)))
    else:
        v = packet["result"]["volume"]
        exact = BATH + sum(w*(p[2]-ORIGIN[2]) for w, p in zip(v["power_W"], v["points_m"]))/(K*AREA)
        for n in (1, 2, 3, 4, 8):
            result = solve(instrument(packet, n))
            sensor = result["thermometers"]["corner"]
            print(json.dumps(dict(layers=n, expected_K=exact, predicted_K=sensor["temperature_K"],
                                  bias_K=sensor["temperature_K"]-exact)))

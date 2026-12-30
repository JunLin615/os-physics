"""Compare a registered thermometer across pressure tolerances at the middle root."""
import json

from benchmarks.shoe_separatrix import screen


def case():
    data = screen()
    data["initial_Pa"] = data["initial_Pa"][:1]
    mesh = data["model"]["structure"]
    faces = mesh["stops"][0]["faces"]
    ids = sorted(set(sum(faces, [])))
    sensor = dict(frame=mesh["frame"], faces=faces, response=[1.]*len(ids),
                  nodes_m=[mesh["nodes_m"][i] for i in ids],
                  triangles=[[ids.index(i) for i in reversed(face)] for face in faces])
    spec = dict(source="synthetic warm sensor", tau_s=.2, initial_K=302.,
                windows_s=[[0., 1.e-8], [0., .2], [.6, 1.]])
    data["model"]["thermometers"] = dict(stop=dict(sensor, readout=spec))
    return data


if __name__ == "__main__":
    print(json.dumps(case(), allow_nan=False))

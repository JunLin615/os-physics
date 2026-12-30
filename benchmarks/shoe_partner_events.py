"""Resolve edge and pressure events between saved rocking states."""
import json

import numpy as np

from os_physics.contact_partner import crossings, impulse
from .shoe_partner_history import crossing


def compare(rows, duration_s=.001):
    output = []
    for start, end in zip(rows, rows[1:]):
        a, b = start["partner"], end["partner"]
        shapes = np.array(a["shoe_shape"])
        if not np.array_equal(shapes, b["shoe_shape"]):
            raise ValueError("use the same shoe material points at both saves")
        area = np.asarray(a["area_m2"])
        plate = [a["platen_xyz_m"], b["platen_xyz_m"]]
        q = shapes @ np.array([a["shoe_xyz_m"], b["shoe_xyz_m"]])
        events = [crossings(plate, start["local_faces"], path, duration_s)
                  for path in q.transpose(1, 0, 2)]
        integrals = [impulse(plate, start["local_faces"], path, duration_s, a["kn_Pa_m"])
                     for path in q.transpose(1, 0, 2)]
        active = 0.
        outside = 0.
        for w, intervals in zip(area, events):
            for r in intervals:
                measure = w*(r["end_s"]-r["start_s"])
                if r["active"]:
                    active += measure
                if r["face"] is None:
                    outside += measure
        p, s = np.array(a["signed_Pa"]), np.array(b["signed_Pa"])
        fraction = (np.minimum(p, s) >= 0.).astype(float)
        fraction[np.maximum(p, s) <= 0.] = 0.
        mixed = np.sign(p)*np.sign(s) < 0.
        fraction[mixed] = np.maximum(p, s)[mixed]/abs(p-s)[mixed]
        affine = .5*fraction*(np.maximum(0., p)+np.maximum(0., s))
        output.append(dict(impulse_N_s=float(area @ [r["impulse_Pa_s"] for r in integrals]),
                           radius_N_s=float(area @ [r["radius_Pa_s"] for r in integrals]),
                           affine_pressure_N_s=float(duration_s*(area @ affine)),
                           active_m2_s=float(active), outside_m2_s=float(outside),
                           affine_pressure_m2_s=float(duration_s*(fraction @ area)), events=events))
    return output


if __name__ == "__main__":
    print(json.dumps(compare(crossing()), allow_nan=False))

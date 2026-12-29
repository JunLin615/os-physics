"""Contact history comparison on the whole synthetic reversing shoe."""
import json

from os_physics import solve
from .shoe_window import request


def pair(a, b):
    left, right = a["a"], b["a"]
    other = dict(b["area_history"])
    other.pop("window_s")
    return dict(kind="overlap", frame=a["frame"], a=left,
                b=dict(right, triangles=[tri[::-1] for tri in right["triangles"]]),
                area_history=a["area_history"], b_history=other)


if __name__ == "__main__":
    a = request(steps=4)
    for shape, steps in (((2,2,1),16), ((4,2,2),8), ((4,4,2),8)):
        try:
            result = solve(pair(a, request(shape, steps)))["area_history"]
            print(json.dumps(dict(shape=shape, steps=steps, **result)), flush=True)
        except (RuntimeError, ValueError) as exc:
            print(json.dumps(dict(shape=shape, steps=steps, unresolved=str(exc))), flush=True)

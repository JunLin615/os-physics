"""Same nodal positions with different lateral and thickness continuity."""
from itertools import product
import json

from .bow_piecewise import study


if __name__ == "__main__":
    for p, q in product((2, 3), repeat=2):
        orders = (p, p, q)
        cells = tuple(6//k for k in orders)
        print(json.dumps(study(cells, 0., orders=orders), allow_nan=False), flush=True)

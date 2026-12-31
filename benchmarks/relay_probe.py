"""Compare two ray intersections on the deformed first relay skin."""
import json
import sys
from pathlib import Path

import numpy as np

from os_physics import instrument


def check(report):
    selection = report["sheets"][0]["solution"]["selection"]
    args = (selection["observation"],selection["index"],[[.012,.0002,.0031]],
            [[-1,0,0]],[1.],.02)
    first,second = [instrument.trace(*args,backend=k)["hits"][0] for k in ("physics","optics")]
    return dict(point_difference_m=float(np.linalg.norm(np.subtract(
        first["point_m"],second["point_m"]))),direction_difference=float(np.linalg.norm(
        np.subtract(first["reflected_direction"],second["reflected_direction"]))))


if __name__=="__main__":
    print(json.dumps(check(json.loads(Path(sys.argv[1]).read_text()))))

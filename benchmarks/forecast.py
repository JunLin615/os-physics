"""Compare two design temperatures using the same calibrated mounts."""
import json
from pathlib import Path

from os_physics.identify import solve


def case():
    data = json.loads((Path(__file__).parents[1]/"studies/support_heat.json").read_text())
    data["forecasts"] = []
    for name, power, right in (("nominal", 6., 303.), ("alternative", 3., 306.)):
        model = dict(kind="thermal", power_W=[power, 0., 0.],
                     fixed_K={"1": 300., "2": right}, links=[[0, 1, 1.], [0, 2, 1.]])
        data["forecasts"].append(dict(name=name, model=model,
                                      bindings={"links/0/2": "left", "links/1/2": "right"},
                                      readings=[dict(path="temperature_K/0")]))
    return data


if __name__ == "__main__":
    import sys
    data = case()
    if "--emit" in sys.argv:
        print(json.dumps(data))
    else:
        r = solve(**data)
        print(json.dumps({k: r[k] for k in ("forecasts", "forecast_covariance")}))

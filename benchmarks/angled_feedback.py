"""Two exterior faces on one synthetic tetrahedron, actual Photonics callback."""
import json
from pathlib import Path
from math import isclose

from os_photonics import solve
from os_physics.feedback import iterate


def main():
    root = Path(__file__).resolve().parents[1]
    case, beam, law = [json.loads((root/p).read_text()) for p in
                       ("examples/assembly.json", "studies/beam.json", "studies/feedback.json")]
    case["triangles"] = [[0, 2, 1], [0, 1, 3]]
    for ray, point in zip(beam["rays"], [[.0002,.0003,0], [.0004,0,.0001]]):
        ray.pop("angle_deg")
        ray["point_m"] = point
    result = iterate(case, beam, solve, **law, target_normals=[[0,0,-1], [0,-1,0]],
                     incident_directions=[[0,0,1], [.8,.6,0]], max_angle_deg=.1)
    projection = result["assembly"]["projection"]
    surface = result["surface"]
    assert surface["triangle_indices"] == projection["triangle_indices"] == [0, 1]
    assert isclose(surface["local_angle_deg"][1], 53.130102354, abs_tol=1e-8)
    assert abs(result["trace"][-1]["balance_W"]) < 1e-10
    assert abs(projection["balance_error_W"]) < 1e-10
    print(json.dumps(dict(angles_deg=surface["local_angle_deg"], last=result["trace"][-1],
                          centroid_shift_m=projection["covered_centroid_shift_m"],
                          temperature_K=surface["temperature_K"])))


if __name__ == "__main__":
    main()

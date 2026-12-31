"""Optional native CAD pick, two independent triangle traces and thermal re-solves."""
import json

import numpy as np

from os_physics import examples, import_contact


def build_case():
    from os_mech import build
    from os_mech.observation import observe, pick

    part = build(dict(schema="os-mech/design/1", units="mm", result="blank", features=[
        dict(id="blank", op="box", origin=[0, 0, 0], size=[10]*3)]))
    packet = observe(part)
    item = packet["instances"][0]
    vertices = np.asarray(item["vertices_mm"])
    triangle = next(i for i, f in enumerate(item["triangles"]) if (vertices[f, 0] == 0).all())
    selection = pick(part, packet, instance=None, triangle=triangle, weights=[1/3]*3)
    case = examples.load("workflow/instrument")["inputs"]["assembly"]
    case["observations"]["optic"]["face"] = ["hot", "mount"]
    rays = dict(origins_m=[[-.1,.002,.007], [-.1,.008,.003], [-.1,.012,.003]],
                directions=[[1,0,0]]*3, power_W=[.8,.2,.5], absorptance=.25)
    case["instrument"] = dict(source="Synthetic 10 mm Mech cube, fixed rays from -x, opaque coating",
                              frame="bench", packet=packet, pick=selection, observation="optic",
                              schedule=[rays, rays, None], tolerance_W=1e-9)
    return case


def check():
    case = build_case()
    results = {}
    for backend in ("physics", "optics"):
        case["instrument"]["backend"] = backend
        fields = import_contact.solve(**case)
        audit = fields["case"]["metadata"]["instrument"]
        obs = fields["observations"]["optic"]["history"]
        results[backend] = dict(heat=audit, temperature_K=[s["area_mean_K"] for s in obs])
    for a, b in zip(results["physics"]["heat"]["stages"], results["optics"]["heat"]["stages"]):
        assert a["missed"] == b["missed"] == [2]
        for key in ("point_m", "reflected_direction"):
            np.testing.assert_allclose([r[key] for r in a["hits"]], [r[key] for r in b["hits"]],
                                       atol=1e-12, rtol=0)
        np.testing.assert_allclose(a["applied_nodal_W"], b["applied_nodal_W"], atol=1e-12, rtol=0)
    np.testing.assert_allclose(results["physics"]["temperature_K"], results["optics"]["temperature_K"],
                               atol=1e-9, rtol=0)
    return results


if __name__ == "__main__":
    print(json.dumps(check(), allow_nan=False, indent=2))

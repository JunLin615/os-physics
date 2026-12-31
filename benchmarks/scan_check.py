"""Synthetic cross-engine scan check. Run from the Physics checkout."""

import json, subprocess, hashlib
import numpy as np
from os_physics import examples, workflow

flow = examples.load("workflow/scan")
job = flow["inputs"]["grid"]
beam = json.load(open("studies/beam.json"))
for key in ("right", "left"):
    if key == "left":
        beam["rays"][0]["point_m"], beam["rays"][1]["point_m"] = (
            beam["rays"][1]["point_m"],
            beam["rays"][0]["point_m"],
        )
    out = subprocess.check_output(
        ["node", "../os-photonics/os_photonics/cli.cjs"],
        input=json.dumps(beam).encode(),
    )
    print(hashlib.sha256(out).hexdigest())
    job["calculations"][key] = json.loads(out)
steps = workflow.solve(**flow)["steps"]
p = job["calculations"]["right"]["result"]["heat"]["power_W"]
for k in ["grid", "coupon"]:
    r = steps[k]["fields"]
    print(
        k,
        r["total_absorbed_J"],
        r["rise_K"][-1],
        max(abs(i["imbalance_J"]) for i in r["fields"]["intervals"]),
    )
    assert abs(r["total_absorbed_J"] - 0.03 * sum(p)) < 1e-14
u = steps["coupon"]["fields"]["fields"]["structure"]["displacement_m"][0]
print(u)
# Independent backward Euler on the three free thermal nodes
K = 0.01 * 1.5 / 6 * np.array([[3, -1, -1], [-1, 1, 0], [-1, 0, 1]])
C = np.eye(3) * 0.01**3 * 2e6 / 24
T = np.zeros(3)
for dt, (a, b), row in zip(
    [0.01, 0.02, 0.01], [p, p[::-1], [0, 0]], steps["coupon"]["fields"]["rise_K"][1:]
):
    T = np.linalg.solve(C + dt * K, C @ T + dt * np.array([a + 0.9 * b, 0.1 * b, 0]))
    np.testing.assert_allclose(T, row[:3], atol=1e-12, rtol=0)
np.testing.assert_allclose(
    u, -0.01 * 8e-6 * T.sum() / 4 * (1 + 0.25) / (3 * (1 - 0.25)), rtol=1e-10
)

"""Synthetic cross-engine scan check. Run from the Physics checkout."""

import json, subprocess, hashlib
import numpy as np
from os_physics import examples, workflow

flow = examples.load("workflow/scan")
job = flow["inputs"]["grid"]
with open("studies/beam.json", encoding="utf8") as stream:
    beam = json.load(stream)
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

# Same optical calculations on tagged clamped pads, 1 s then 2 s then dark.
contact = examples.load("workflow/contact_scan")
contact["inputs"]["assembly"]["beams"]["scan"]["calculations"] = job["calculations"]
steps = workflow.solve(**contact)["steps"]
mount = steps["mount"]["fields"]
nodes = np.asarray(mount["case"]["structure"]["nodes_m"])
for i, (dt, watts) in enumerate([(1, p), (2, p[::-1]), (7, [0, 0])]):
    q = mount["case"]["steps"][i].get("extra_power_W", np.zeros(len(nodes)))
    np.testing.assert_allclose(
        np.array(q) @ nodes,
        np.array(watts) @ [[0, .003, .007], [0, .004, .007]], atol=1e-16)
    state = mount["result"]["history"][i]
    tie = state["structure"]["ties"][0]
    np.testing.assert_allclose(state["stored_J"], dt * sum(watts), atol=1e-12)
    tension = 1e7 * (5.5e-6 + tie["separation_change_m"] - tie["expansion_m"])
    np.testing.assert_allclose(tie["tension_N"], tension, atol=1e-10)
    print("contact", state["time_s"], state["stored_J"], tension,
          steps["detector"]["fields"]["samples"][i]["reading_rad"])

# Reuse optical powers, intersecting fixed inclined rays with deformed pads.
tracked = examples.load("workflow/tracked_scan")
tracked["inputs"]["assembly"]["beams"]["scan"]["calculations"] = job["calculations"]
steps = workflow.solve(**tracked)["steps"]
mount = steps["mount"]["fields"]
print("reprojection", mount["case"]["metadata"]["retrace"]["maximum_l1_W"])
for i, watts in enumerate([p, p[::-1]]):
    state = mount["result"]["history"][i]
    moved = np.asarray(state["structure"]["deformed_m"])
    q = np.asarray(mount["case"]["steps"][i]["extra_power_W"])
    # Invariant coordinates of parallel lines in the lab frame.
    np.testing.assert_allclose(q @ (moved[:, 1]-.75*moved[:, 0]),
                               np.dot(watts, [.003, .004]), atol=1e-13, rtol=0)
    np.testing.assert_allclose(q @ moved[:, 2], sum(watts)*.007, atol=1e-13, rtol=0)
    np.testing.assert_allclose(state["stored_J"], (i+1)*sum(watts), atol=1e-12, rtol=0)
    print("tracked", state["time_s"], steps["detector"]["fields"]["samples"][i]["reading_rad"])

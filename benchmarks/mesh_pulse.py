"""A translated end load on a heated bar after a cut."""
import json
from benchmarks.mesh_edits import job


def pulse():
    j = job()
    j["layers"].pop()
    j["materials"]["alloy"]["rho_kg_m3"] = 2700
    j["initial_K"] = dict(body=[300+100*x for x,y,z in j["layers"][0]["layer"]["mesh"]["nodes_m"]])
    j["force_N"] = dict(heater=[-2,0,0])
    j["baths"] = dict(heater=dict(K=295, W_m2K=100))
    j["layers"][1]["offsets_m"] = {role:dict(heater=[-.01,0,0]) for role in ("load","bath","gauge")}
    return dict(kind="mesh_pulse", history=j, segments=[dict(dt_s=1e-6, force_N=dict(heater=[1,0,0])),
                dict(dt_s=1e-6)], gauges=dict(end=dict(selection="heater", field="relative_m", axis=[1,0,0])))


if __name__ == "__main__":
    print(json.dumps(pulse()))

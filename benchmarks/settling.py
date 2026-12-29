"""Compare sampled warm-up with an independent continuous solution."""
from pathlib import Path
from math import exp, log
import json
from os_physics import solve


def compare(name, subdivisions, integrator="backward_euler"):
    path = Path(__file__).parents[1]/"examples"/f"monitor_{name}.json"
    case = json.loads(path.read_text())
    network = case["network"]
    h = -case["structure"]["nodes_m"][0][1]
    tau = 10*h / (.02/h + .2)
    target = 2e-5*h / (.002*(.02/h+.2))
    exact = tau * log(target / case["settling_limit_rad"])
    dt = .25/subdivisions
    # Cover at least twice the analytic crossing time.
    times = [dt*i for i in range(int(2*exact/dt)+2)]
    network.update(times_s=times,integrator=integrator)
    result = solve(case)
    error = max(abs(r["pointing_rad"]-target*(1-exp(-t/tau)))
                for t,r in zip(times,result["history"]))
    sample = result["settled_sample_s"]
    if sample is None or abs(result["steady_rad"]-target)>1e-12:
        raise RuntimeError("warm-up unresolved or unexpected steady pointing")
    return dict(mount=name, integrator=integrator, dt_s=dt, continuous_s=exact, sampled_s=sample,
                timing_error_s=sample-exact, max_error_rad=error)


if __name__ == "__main__":
    for mount in ("direct", "post"):
        for subdivisions in (1,4,16):
            print(json.dumps(compare(mount,subdivisions)))
        print(json.dumps(compare(mount,1,"exponential")))

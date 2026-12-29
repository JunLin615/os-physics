"""Identify a mounting datum and section from synthetic restrained forces."""
import argparse
import json

from os_physics import solve

if __package__:
    from .aluminum_motion import properties, table
else:
    from aluminum_motion import properties, table


def case(single=False):
    sources = dict(calibration=dict(E_Pa=[2e8]*9, length_ratio=[i*2e-7 for i in range(-4,5)],
                                    final_K=[.08]))
    for i in range(9):
        sources[f"row{i}"] = dict(length_ratio=[5e-7 if i == j else 0 for j in range(9)])
    runs = []
    for t in ([83] if single else [83,97,109,117]):
        model = dict(table(), restraint=dict(area_m2=[.000102], mount_K=[96.],
                                             final_K=[t], sources=sources))
        budget = solve(model)["restraint"]
        e, length = properties(t)
        force = -1e-4*e*(length/properties(95.)[1]-1.)
        obs = dict(path="restraint/reaction_N/0", value=force, sigma=1.,
                   shared={name: effects[0] for name, effects in budget["shared_N"].items()})
        runs.append(dict(name=f"{t}K", holdout=t==117, model=model, observations=[obs],
                         bindings={"restraint/mount_K/0":"mount", "restraint/area_m2/0":"section"}))
    start = dict(mount=96., section=.000102)
    if single:
        # Start on the solution manifold to isolate rank from optimizer excursions.
        start["section"] *= force/budget["reaction_N"][0]
    return dict(source="Synthetic axial loads from public aluminum correlations, assumed noise",
                initial=start, experiments=runs, diagnose_null=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--single", action="store_true")
    print(json.dumps(case(parser.parse_args().single)))

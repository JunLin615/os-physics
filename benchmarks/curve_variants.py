"""Parameter uncertainty from a discrete choice of fit intervals."""
import json

from os_physics import solve

if __package__:
    from .aluminum_motion import properties, table
else:
    from aluminum_motion import properties, table


def case():
    runs = []
    for temp in [83.,89.,97.,81.,87.,99.]:
        e, length = properties(temp)
        force = -1e-4*e*(length/properties(95.)[1]-1.)
        model = dict(table(), restraint=dict(area_m2=[1e-4], mount_K=[95.], final_K=[temp],
                                             sources=dict(probe=dict(final_K=[.005]))))
        probe = solve(model)["restraint"]["shared_N"]["probe"][0]
        runs.append(dict(name=f"{temp:g}K", model=model, holdout=temp in (81,87,99),
                         bindings={"restraint/mount_K/0":"mount", "restraint/area_m2/0":"area"},
                         observations=[dict(path="restraint/reaction_N/0", value=force, sigma=.5, shared={"probe":probe})]))
    return dict(source="Synthetic loads from public curve, equal scenario weights and 0.5 N noise",
                initial=dict(mount=95., area=1e-4), experiments=runs,
                curve_variants=dict(wide=dict(first=0,last=8,probability=.5),
                                    local=dict(first=0,last=4,probability=.5)))


if __name__ == "__main__":
    print(json.dumps(case()))

"""Match a prescribed gradient, then switch on force-dependent heat removal."""
import argparse
import json
from os_physics import solve

if __package__:
    from .finite_fixture import case as fixture
else:
    from finite_fixture import case as fixture


def case(gap_nm=10., bath_K=299., slope=25000., steps=1, duration=.5):
    if type(steps) is not int or steps<1:
        raise ValueError("need positive steps")
    model = fixture(gap_nm=gap_nm)
    s = model["structure"]
    grid = solve(dict(kind="mesh",frame="bench",size_m=[.02,.008,.004],shape=[10,2,1]))
    if s["nodes_m"]!=grid["nodes_m"]:
        raise ValueError("unregistered underside")
    # Retain each triangle once, including the background coefficient
    # on the future force-dependent stop.
    faces = grid["faces"]["z-"]
    supports = [row["faces"] for row in s["stops"]]
    bare = [face for face in faces if not any(face in group for group in supports)]
    if len(bare)+sum(map(len,supports))!=len(faces):
        raise ValueError("inconsistent underside partition")
    model.update(fixed_K={str(i):[300.1]*(steps+1) for i in grid["node_sets"]["z+"]},
                 initial_K=[300.1 if z else 300. for x,y,z in s["nodes_m"]],
                 capacity_J_m3K=[2e6], times_s=[duration*i/steps for i in range(steps+1)],
                 thermal_baths=[dict(faces=group,h_W_m2K=2500.,bath_K=bath_K)
                                for group in supports[:3]+[bare]],
                 stop_feedback=dict(stop=3,bath_K=bath_K,source="Synthetic common sink plus force term",
                                    background_W_m2K=2500.,slope_W_m2K_N=slope,bracket_N=[0.,.3]))
    model["metadata"].update(initial_bottom_K=model["metadata"].pop("bottom_K"),
                             source="Synthetic plate with lower contact cooling")
    return model


def evaluate(**settings):
    model = case(**settings)
    result = solve(model)
    i,j = model["metadata"]["probes"]
    u = result["structure"]["displacement_m"]
    rows = result["intervals"]
    feedback = rows[-1]["stop_feedback"]
    return dict(settings=settings, tilt_rad=(u[i][2]-u[j][2])/.008,
                compression_N=feedback["compression_N"], contact_K=feedback["mean_temperature_K"],
                h_W_m2K=feedback["h_W_m2K"], mismatch_N=feedback["mismatch_N"],
                contact_J=sum(r["stop_feedback"]["heat_J"] for r in rows),
                upper_input_J=-sum(sum(r["thermostat_J"]) for r in rows),
                fixed_baths_J=sum(sum(r["bath_J"]) for r in rows),
                stored_J=sum(r["stored_J"] for r in rows),
                max_imbalance_J=max(abs(r["imbalance_J"]) for r in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gap-nm",type=float,default=10.)
    parser.add_argument("--bath-K",type=float,default=299.)
    parser.add_argument("--steps",type=int,default=1)
    parser.add_argument("--slope",type=float,default=25000.)
    parser.add_argument("--emit",action="store_true")
    args = vars(parser.parse_args())
    emit = args.pop("emit")
    print(json.dumps(case(**args) if emit else evaluate(**args),allow_nan=False))

"""Separate bonded instrument seats and posts on an independently cooled bench."""
from copy import deepcopy

from . import bench


def example(offset_m=0., stiffness_N_m3=5e11, conductance_W_m2K=1500,
            capacity_J_K=.4, shortening_m=5.5e-6):
    if not abs(offset_m) < .01:
        raise ValueError("keep partial overlap with each seat")
    job = bench.example(False, 2000)
    a = job["assembly"]
    a["ties"][0]["capacity_J_K"] = capacity_J_K
    for stage in a["stages"]:
        stage["shortening_m"] = [shortening_m]
    a["joints"] = []
    for bath in a["baths"]:
        pad = bath["face"][0]
        name = pad+"_post"
        bath["face"][0] = name
        post = deepcopy(a["bodies"][pad])
        del a["bodies"][pad]["foundations"]
        mesh = post["mesh"]
        # Stretch the example cube vertically and give the upper face a seat tag.
        head, rows = mesh["text"].split("$Nodes\n8\n")
        points, tail = rows.split("$EndNodes")
        points = [line.rsplit(" ", 1)[0]+" "+str(2*int(line.split()[-1]))
                  for line in points.splitlines()]
        mesh["text"] = (head.replace('4\n2 1 "mount"', '5\n2 5 "seat"\n2 1 "mount"')
                        +"$Nodes\n8\n"+"\n".join(points)+"\n$EndNodes"
                        +tail.replace("$Elements\n12", "$Elements\n14")
                        .replace("$EndElements", "13 2 2 5 5 5 6 8\n14 2 2 5 5 5 8 7\n$EndElements"))
        mesh["placement"] = dict(local_frame=name, axes=[[1,0,0],[0,1,0],[0,0,1]],
                                 origin_m=[0 if pad == "hot" else .01, offset_m, -.02])
        a["bodies"][name] = post
        a["thermal"]["initial_K"][name] = 300
        a["joints"].append(dict(a=[pad, "foot"], b=[name, "seat"],
                                overlap_m2=.01*(.01-abs(offset_m)),
                                stiffness_N_m3=stiffness_N_m3, conductance_W_m2K=conductance_W_m2K))
    return job


def compare(groups):
    """Each row is a simultaneous setting of assembly tolerances."""
    rows = {}
    for name, settings in groups.items():
        result = bench.solve(**example(**settings))
        rows[name] = dict(settings=settings, phases=result["phases"], end_s=result["end_s"],
                          targets=result["targets"])
    return rows


def lift_off(offset_m=.001, gap_m=1e-7, guide_N_m3=1e10, lift_N=.5,
             kn_Pa_m=5e11, kt_Pa_m=1e11, mu=.3, background_W_m2K=50.,
             slope_W_KN=.01):
    """Guided pads seat under gravity, unload during heating, then reseat."""
    job = example(offset_m)
    a = job["assembly"]
    clock = a["thermal"]["times_s"]
    for seat in a.pop("joints"):
        pad, foot = seat["a"]
        # The separate guide remains attached when the post loses contact.
        a["bodies"][pad]["foundations"] = {foot: dict(stiffness_N_m3=guide_N_m3)}
        a["pairs"].append(dict(a=seat["a"], b=seat["b"], overlap_m2=seat["overlap_m2"],
                               gap_m=gap_m, kn_Pa_m=kn_Pa_m, kt_Pa_m=kt_Pa_m, mu=mu,
                               background_W_m2K=background_W_m2K, slope_W_KN=slope_W_KN))
        for t, stage in zip(clock[1:], a["stages"]):
            if clock[1] < t <= job["switch_s"]:
                stage.setdefault("loads", []).append(dict(face=seat["a"], force_N=[0, 0, lift_N]))
    job["max_extensions"] = 0
    return job


def periodic(**settings):
    """Observe the last minute of heating and cooling after each release."""
    case = lift_off(**settings)
    case["assembly"]["ties"][0]["core_initial_K"] = 310.
    case.update(cycles=5, phase_check=dict(
        windows_s=[[240, 300], [540, 600]], consecutive=2, limit_K=.05,
        limit_rad=1e-7, drift_floor_rad=1e-9, max_far_loss_J=.065))
    return case


def periodic_risk():
    """Compare two gap conductances on paired seat, load and calibration draws."""
    def design(background):
        job = periodic(background_W_m2K=background)
        job["cycles"] = 4
        return job

    parameters = {f"assembly/pairs/{i}/gap_m": "m" for i in (1, 2)}
    parameters.update({f"assembly/stages/{i}/loads/{k}/force_N/2": "N"
                       for i in range(1, 10) for k in (0, 1)})
    parameters.update({"detector/baseline_m": "m", "detector/spot/power_W/0": "W"})
    draws = []
    for p, gap, force, baseline, power in (
            (.5, 1e-7, .5, .01, .001), (.3, 8e-8, .45, .00995, .00105),
            (.2, 1.2e-7, .55, .01005, .0011)):
        values = [gap]*2 + [force]*18 + [baseline, power]
        draws.append(dict(probability=p, values=dict(zip(parameters, values, strict=True))))
    readings = {f"periodic/deadline_{k}": "1" for k in ("failed", "unconfirmed")}
    readings.update({"periodic/rows/3/gates/1/far/missed_J": "J",
                     "repetition/rows/2/previous/max_delta_K": "K",
                     "repetition/failed_fraction": "1"})
    criteria = {path: dict(target=0, limit=0, tie=0)
                for path in readings if path.startswith("periodic/deadline")}
    return dict(source="Synthetic paired gap, lift, baseline and spot power on released seats.",
                analysis="bench", model=design(50.), parameters=parameters, readings=readings,
                samples=draws, comparison=dict(model=design(200.), criteria=criteria))


def sequenced(first="hot", clamp_m=1e-6):
    """Seat once, tighten two post ties in order, then cycle the instrument."""
    if first not in ("hot", "cold"):
        raise ValueError("choose hot or cold first")
    job = periodic()
    a = job["assembly"]
    for pad in ("hot", "cold"):
        a["ties"].append(dict(a=[pad, "foot"], b=[pad+"_post", "foot"],
                              stiffness_N_m=1e6, mass_kg=.001))
    for step in a["stages"]:
        step["shortening_m"].extend([clamp_m, clamp_m])
    start = a["stages"][0]
    start["shortening_m"][1:] = [-5e-6, -5e-6]
    for pad in (first, "cold" if first == "hot" else "hot"):
        start = deepcopy(start)
        start["shortening_m"][1 if pad == "hot" else 2] = clamp_m
        a["stages"].insert(1 if pad == first else 2, start)
    clock = a["thermal"]["times_s"]
    clock[2:] = [2, 3] + [t+2 for t in clock[2:]]
    job["switch_s"] += 2
    job["seating_steps"] = 3
    return job

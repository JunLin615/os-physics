"""Discover, copy and run packaged model, analysis and workflow inputs."""
from pathlib import Path

from .project import loads, run


_ANALYSES = {
    "coolant_waves": "coolant_waves", "stage_hot_reference": "stage_hot_reference",
    "pupil_pose": "pupil_pose",
    "parallel_cycle": "parallel_cycle", "stage_cycles": "stage_cycles",
    "line_cycle": "line_cycle", "partition_contact": "partition_history", "pulse_swept": "solid_pulse",
    "partition_history": "partition_history", "follower_wear": "follower_wear",
    "cad_reshape": "cad_reshape", "follower_remesh": "follower_remesh",
    "event_pulse": "event_pulse",
    "hot_etalon": "hot_etalon", "hot_backing": "hot_etalon",
    "etalon": "etalon",
    "follower_slip": "follower_solid", "chamber_loop": "thermal_loop",
    "return_ports": "return_ports",
    "follower_solid": "follower_solid", "solid_pulse": "solid_pulse",
    "faceted_jacket": "solid_loop", "level_network": "thermal_loop",
    "freeze_motion": "freeze_motion", "score_motion": "score_motion",
    "follower_contact": "follower_contact", "coherent_return": "coherent_return",
    "rebuild_p1": "rebuild_p1", "hot_modes": "hot_modes", "sealed_loop": "thermal_loop",
    "aperture_waves": "aperture_waves",
    "curved_contact": "curved_contact",
    "solid_loop": "solid_loop",
    "sealed_tank": "sealed_tank", "return_wave": "return_wave",
    "thermal_loop": "thermal_loop", "wear_study": "wear_study",
    "mirror_transient": "mirror_transient",
    "layer_cooling": "layer_cooling",
    "quadratic_heat": "quadratic_heat",
    "raw_motion": "raw_motion",
    "specimen_motion": "specimen_motion",
    "bracket_frontier": "frontier",
    "beam_face": "beam_face",
    "remesh": "remesh",
    "remesh_contact": "remesh",
    "contact_chart": "contact_chart", "chart_solid": "contact_chart",
    "chart_pair": "contact_chart",
    "layer_contact": "layer_contact",
    "recovery_pulse": "bench",
    "thermal_cycles": "bench",
    "lift_off": "bench",
    "beam_series": "beam_series",
    "mount_variants": "variants",
    "spreader_design": "variants", "bracket_design": "variants",
    "base_pulse": "base_history", "nodal_history": "base_history", "base_sweep": "base_sweep",
    "angle_shared": "angle_stability", "angle_stability": "angle_stability",
    "calibration": "calibrate", "correlation": "correlate", "quality": "quality",
    "support_noise": "identify", "import_solid": "import_solid", "stop_variants": "variants",
    "import_contact": "import_contact",
    "named_cavity": "import_contact", "open_cavity": "import_contact",
    "cavity_zones": "import_contact", "cavity_sky": "import_contact",
    "tie_preload": "import_contact",
    "tie_pulse": "import_contact",
    "instrument_heat": "import_contact",
    "mount_supports": "import_contact",
    "mount_modes": "import_contact",
    "mount_harmonic": "import_contact",
    "signal_loss": "ensemble",
    "signal_joint": "ensemble", "signal_gate": "ensemble",
    "signal_controls": "ensemble",
    "mount_heating": "import_contact",
    "mount_drift": "import_contact",
    "calorimetry": "calorimetry", "exchanger": "exchanger", "area_history": "area_history",
    "patch_array": "patch_array", "patch_motion": "patch_motion", "patch_strain": "patch_strain",
    "paired_exposure": "paired_exposure", "coherent_exposure": "coherent_exposure",
    "temperature_duration": "temperature_duration", "thermal_slopes": "thermal_slopes",
    "thermal_zones": "thermal_slopes", "probe_events": "probe_events", "probe_resets": "probe_resets",
}


def _directory(name, source):
    package = Path(__file__).resolve().parent
    if (package/name).is_dir():
        return package/name
    # Editable installs and direct checkouts use the original input files.
    if (package.parent/"pyproject.toml").is_file() and (package.parent/source).is_dir():
        return package.parent/source
    raise ValueError("example data unavailable, reinstall OS Physics with its package data")


def _entries():
    for path in sorted(_directory("samples", "examples").glob("*.json")):
        yield path.stem, path, "model", None
    studies = _directory("study_inputs", "studies")
    for name, analysis in _ANALYSES.items():
        yield "analysis/"+name, studies/(name+".json"), "analysis", analysis
    yield "workflow/instrument_tensor", studies/"instrument_heat.json", "workflow", None
    yield "workflow/instrument_bulk", studies/"instrument_heat.json", "workflow", None
    yield "workflow/instrument_mixed", studies/"instrument_heat.json", "workflow", None
    yield "workflow/instrument_jones", studies/"instrument_heat.json", "workflow", None
    yield "workflow/instrument_splitter", studies/"instrument_heat.json", "workflow", None
    yield "workflow/instrument_coating", studies/"instrument_heat.json", "workflow", None
    yield "workflow/instrument_scene", studies/"instrument_heat.json", "workflow", None
    yield "workflow/instrument_path", studies/"instrument_heat.json", "workflow", None
    yield "workflow/instrument", studies/"instrument.json", "workflow", None
    yield "workflow/assembly", studies/"assembly_workflow.json", "workflow", None
    yield "workflow/assembly_audit", studies/"assembly_audit.json", "workflow", None
    yield "workflow/periodic_update", studies/"post_mount.json", "workflow", None
    yield "workflow/periodic_risk", studies/"post_mount.json", "workflow", None
    yield "workflow/bench_risk", studies/"post_mount.json", "workflow", None
    yield "workflow/bench_cycle", studies/"post_mount.json", "workflow", None
    yield "workflow/post_mount", studies/"post_mount.json", "workflow", None
    yield "workflow/table_heat", studies/"table_heat.json", "workflow", None
    yield "workflow/hot_readout", studies/"mount_heating.json", "workflow", None
    yield "workflow/slip_readout", studies/"follower_slip.json", "workflow", None
    yield "workflow/release", studies/"follower_solid.json", "workflow", None
    yield "workflow/coupon", studies/"import_solid.json", "workflow", None
    yield "workflow/beam", studies/"beam_face.json", "workflow", None
    yield "workflow/sensor_detection", studies/"sensor_selection.json", "workflow", None
    yield "workflow/sensor_censor", studies/"sensor_selection.json", "workflow", None
    yield "workflow/sensor_update", studies/"sensor_selection.json", "workflow", None
    yield "workflow/sensor_selection", studies/"sensor_selection.json", "workflow", None
    yield "workflow/scan_design", studies/"scan_design.json", "workflow", None
    yield "workflow/pulse_design", studies/"pulse_design.json", "workflow", None
    yield "workflow/pulse_monitor", studies/"pulse_monitor.json", "workflow", None
    yield "workflow/absorbing_scan", studies/"absorption.json", "workflow", None
    yield "workflow/swept_pulse", studies/"blade_pulse.json", "workflow", None
    yield "workflow/blade_pulse", studies/"blade_pulse.json", "workflow", None
    yield "workflow/spectral_pulse", studies/"spectral_pulse.json", "workflow", None
    yield "workflow/rocking_pulse", studies/"live_pulse.json", "workflow", None
    yield "workflow/live_pulse", studies/"live_pulse.json", "workflow", None
    yield "workflow/stack_scan", studies/"stack_scan.json", "workflow", None
    yield "workflow/tracked_scan", studies/"retrace.json", "workflow", None
    yield "workflow/contact_scan", studies/"contact_scan.json", "workflow", None
    yield "workflow/contact_monitor", studies/"contact_detector.json", "workflow", None
    yield "workflow/scan_monitor", studies/"scan_detector.json", "workflow", None
    yield "workflow/vibration_monitor", studies/"dynamic_detector.json", "workflow", None
    yield "workflow/scan", studies/"scan.json", "workflow", None
    yield "workflow/mounts", studies/"mount_variants.json", "workflow", None


def catalog():
    """Map example IDs to the corresponding model, analysis or workflow."""
    result = {}
    for name, path, mode, analysis in _entries():
        row = dict(mode=mode)
        if mode == "model":
            row["kind"] = loads(path.read_text(encoding="utf8"))["kind"]
        if analysis:
            row["analysis"] = analysis
        result[name] = row
    return result


def _cycle(job):
    design = job["inputs"]["design"]
    assembly = design["inputs"]["assembly"]
    for case in (job, design):
        case["source"] = "Synthetic bench monitor under gravity, warm-up and recovery"
    for body in assembly["bodies"].values():
        del body["fixed_K"]
    for field in ("vibration", "beams", "retrace"):
        del assembly[field]
    assembly["relaxation"] = 1.0
    assembly["gravity_m_s2"] = [0, 0, -9.81]
    assembly["baths"] = [dict(face=[name, "foot"], temperature_K=300, conductance_W_m2K=2000)
                         for name in assembly["bodies"]]
    # Start with an isothermal seating step before turning on the heater.
    clock = [0, 1, 3, 6, 11, 21, 41, 81, 121, 201, 301, 303, 306, 311, 321, 341, 381, 421, 501, 601]
    assembly["thermal"]["times_s"] = clock
    assembly["stages"] = [
        dict(shortening_m=[5.5e-6], heaters=[dict(face=["hot", "mount"],
                                                 power_W=0.1 if 1 < t <= 301 else 0)])
        for t in clock[1:]]
    detector = design["steps"][1]
    sensor = detector["case"]
    del sensor["exposures"]
    sensor["source"] = "Synthetic passive spot fixed in the stationary bench frame"
    sensor["criteria"] = dict(limit_rad=1e-6, dwell_s=40, phases=dict(
        warm=dict(start_s=1, end_s=301, reference_s=301),
        cool=dict(start_s=301, end_s=601, reference_s=1)))
    detector["bind"] = {k: v.replace("/vibration/", "/") for k, v in detector["bind"].items()}
    compare = job["steps"][0]["case"]
    post = compare["variants"]["post"]
    edits = dict(
        insulated={f"baths/{i}/conductance_W_m2K": 250 for i in range(2)},
        soft={f"bodies/{body}/foundations/foot/stiffness_N_m3": 5e10
              for body in assembly["bodies"]},
        tight={f"stages/{i}/shortening_m/0": 6.5e-6 for i in range(len(clock)-1)},
        horizontal={"gravity_m_s2": [0, -9.81, 0]})
    for name, changes in edits.items():
        paths = {"inputs/assembly/"+k: v for k, v in changes.items()}
        compare["variants"]["direct_"+name] = paths
        compare["variants"]["post_"+name] = {**post, **paths}
    compare["metrics"] = {
        f"{phase}_{key}": f"steps/detector/fields/summary/phases/{phase}/{key}"
        for phase in ("warm", "cool") for key in ("elapsed_s", "sampled_peak_rad", "sampled_peak_s")}
    for i, state in ((0, "cold"), (9, "warm"), (18, "return")):
        compare["metrics"][state+"_rad"] = f"steps/detector/fields/samples/{i}/error_rad"
        compare["metrics"][state+"_K"] = f"steps/mount/fields/observations/optic/history/{i}/area_mean_K"
    for i, t in enumerate(clock[1:]):
        for axis in range(2):
            compare["metrics"][f"axis{axis}_{t}s_rad"] = (
                f"steps/detector/fields/samples/{i}/reading_rad/{axis}")
    return job


def _lookup(name):
    for key, path, mode, analysis in _entries():
        if key == name:
            data = loads(path.read_text(encoding="utf8"))
            if key == "workflow/bench_cycle":
                data = _cycle(load("workflow/post_mount"))
            if key == "workflow/post_mount":
                job = load("workflow/pulse_design")
                job["source"] = "Synthetic direct feet versus two solid 20 mm posts"
                assembly = job["inputs"]["design"]["inputs"]["assembly"]
                edits = {}
                for name, body in assembly["bodies"].items():
                    body["mesh"]["text"] = data["direct"]
                    body["foundations"]["foot"] = body["foundations"].pop("mount")
                    body["fixed_K"] = {"foot": 300}
                    edits[f"inputs/assembly/bodies/{name}/mesh/text"] = data["post"]
                for forces in assembly["vibration"]["transient"]["loads"]:
                    for force in forces:
                        f = force["force_N"][0]
                        force["force_N"] = [f, 0.1*f, -0.05*f]
                comparison = job["steps"][0]["case"]
                comparison["variants"] = {"post": edits}
                comparison["metrics"]["mass_kg"] = "steps/mount/fields/vibration/mass_kg"
                for sensor in assembly["observations"]:
                    for i, time in enumerate(assembly["thermal"]["times_s"][1:]):
                        comparison["metrics"][f"{sensor}_{time}s_K"] = (
                            f"steps/mount/fields/observations/{sensor}/history/{i}/area_mean_K")
                data = job
            if key in ("workflow/periodic_risk", "workflow/periodic_update"):
                from .posts import periodic_risk
                case = periodic_risk()
                if key == "workflow/periodic_update":
                    channels = {}
                    for cycle in (2, 3, 4):
                        path = f"periodic/rows/{cycle-1}/gates/1/far/missed_J"
                        case["readings"][path] = "J"
                        channels[str(cycle)] = dict(path=path, sigma=.002, calibration=dict(
                            zero=dict(offset=.002, pivot=0., gain=0.)))
                    case["selection"] = dict(
                        channels=channels, target="periodic/deadline_failed", count=1,
                        rounds=[{"2": {"above": .063}}, {"3": {"below": .067}}],
                        correlation={"zero": .7}, detection={"4": {"below": .065}})
                data = dict(source=case["source"], inputs={},
                            steps=[dict(name="risk", analysis="ensemble", case=case)])
            if key == "workflow/bench_risk":
                from .bench import risk_example
                case = risk_example()
                data = dict(source=case["source"], inputs={},
                            steps=[dict(name="risk", analysis="ensemble", case=case)])
            if key == "workflow/sensor_detection":
                from ._sensor_selection import detection_example
                data = detection_example(load("workflow/sensor_censor"))
            if key == "workflow/sensor_censor":
                from ._sensor_selection import exposure_example
                data = exposure_example(load("workflow/sensor_selection"))
            if key == "workflow/sensor_update":
                data = load("workflow/sensor_selection")
                data["steps"][0]["case"]["selection"]["observed"] = dict(
                    hot=300.755, cold=None, angle=-1.28e-6)
            if key == "workflow/sensor_selection":
                data = dict(source=data["case"]["source"], inputs=dict(design=load("workflow/contact_scan")),
                            steps=[data])
            if key == "workflow/assembly_audit":
                reference = load("workflow/pulse_monitor")["inputs"]["assembly"]
                rebuilt = load("workflow/pulse_monitor")["inputs"]["assembly"]
                rebuilt["bodies"]["hot"]["foundations"]["mount"]["stiffness_N_m3"] = 5e10
                data = dict(source="Synthetic two-pad support change", steps=[data],
                            inputs=dict(reference=reference, rebuilt=rebuilt))
            if key == "workflow/scan_design":
                design = load("workflow/contact_scan")
                design["steps"][1]["case"]["criteria"] = dict(limit_rad=2.5e-6)
                data = dict(source="Synthetic mount and contact sensitivities",
                            inputs=dict(design=design), steps=[data])
            if key == "workflow/pulse_design":
                design = load("workflow/pulse_monitor")
                design["steps"][1]["case"]["criteria"] = dict(limit_rad=16e-6)
                data = dict(source="Synthetic mount and pulse sensitivity",
                            inputs=dict(design=design), steps=[data])
            if key == "workflow/pulse_monitor":
                job = load("workflow/absorbing_scan")
                assembly = job["inputs"]["assembly"]
                drive = load("analysis/mount_modes")
                assembly["materials"] = drive["materials"]
                assembly["vibration"] = drive["vibration"]
                detector = job["steps"][1]
                detector["case"].update(data)
                detector["bind"] = dict(near="steps/mount/fields/vibration/observations/optic",
                                        far="steps/mount/fields/vibration/observations/reference")
                job["source"] = "Synthetic thermal preload, mechanical pulse and gated spot readout"
                data = job
            if key == "workflow/swept_pulse":
                data = load("workflow/blade_pulse")
                data["source"] = "Synthetic moving blade, heat strap and damped warm support"
                v = data["inputs"]["assembly"]["vibration"]
                v["geometric_stiffness"] = True
                pulse = v["transient"]
                pulse.update(event_step_s=1e-7, update_geometric=True)
                pulse["heat"].update(
                    blade_sweeps=dict(scan=dict(times_s=[0, 9e-6, 20e-6],
                        translation_m=[[0,0,0], [0,.002,0], [0,-.002,0]])),
                    straps=[dict(from_face=["blade","mount"], to_face=["cold","mount"],
                                 conductance_W_K=.1)], damping_fraction=.8, opening_substeps=32)
            if key == "workflow/blade_pulse":
                job = load("workflow/spectral_pulse")
                assembly = job["inputs"]["assembly"]
                assembly["bodies"]["blade"] = data["body"]
                assembly["thermal"]["initial_K"]["blade"] = 300
                assembly["retrace"]["blades"] = dict(scan=data["blade"])
                job["source"] = data["blade"]["source"]
                data = job
            if key == "workflow/spectral_pulse":
                job = load("workflow/live_pulse")
                assembly = job["inputs"]["assembly"]
                green = assembly["retrace"]["stacks"]["scan"]
                assembly["retrace"]["stacks"]["scan"] = dict(by_band=dict(green=green, red=data))
                for calc in assembly["beams"]["scan"]["calculations"].values():
                    bands = {}
                    for ray, label in zip(calc["input"]["rays"], ("green", "red")):
                        ray["band"] = label
                        bands[label] = {k: v*ray["power_W"]
                                        for k, v in calc["result"]["bands"]["green"].items()}
                    calc["result"]["bands"] = bands
                job["source"] = "Synthetic green s and red p heating on a moving pad"
                data = job
            if key == "workflow/rocking_pulse":
                data = load("workflow/live_pulse")
                vibration = data["inputs"]["assembly"]["vibration"]
                del vibration["harmonic"]
                pulse = vibration["transient"]
                pulse.update(base_rotation=dict(origin_m=[.002,.001,0],
                             alpha_rad_s2=[[0,0,3e10*t] for t in pulse["times_s"]]),
                             inertial_observations=True)
                pulse["heat"]["inertial"] = dict(velocity_m_s=[0,-1,0],substeps=2)
                pulse["heat"]["damping_fraction"] = .8
                circuit = load("analysis/thermal_loop")
                circuit["frame"] = data["inputs"]["assembly"]["frame"]
                vibration["damping_loop"] = dict(circuit=circuit,body_nodes=dict(hot=0,cold=1))
                detector = data["steps"][-1]
                detector["case"]["source"] = "Synthetic passive beam fixed in the initial frame"
                detector["bind"] = {k:v.replace("/observations/", "/inertial_observations/")
                                    for k,v in detector["bind"].items()}
            if key == "workflow/live_pulse":
                job = load("workflow/pulse_monitor")
                assembly = job["inputs"]["assembly"]
                assembly["retrace"] = load("workflow/stack_scan")["inputs"]["assembly"]["retrace"]
                assembly["vibration"]["transient"]["heat"] = data
                job["source"] = "Synthetic pulse with live coating absorption and friction heat"
                data = job
            if key == "workflow/stack_scan":
                job = load("workflow/tracked_scan")
                job["inputs"]["assembly"]["retrace"]["stacks"] = data
                job["source"] = "Synthetic moving-face coating feedback"
                data = job
            if key == "workflow/absorbing_scan":
                job = load("workflow/tracked_scan")
                job["inputs"]["assembly"]["retrace"]["absorption"] = data
                job["source"] = "Synthetic temperature-dependent beam heating on moving pads"
                data = job
            if key == "workflow/tracked_scan":
                job = load("workflow/contact_scan")
                job["inputs"]["assembly"]["retrace"] = data
                job["source"] = "Synthetic fixed rays reprojected onto moving pads"
                data = job
            if key == "workflow/contact_scan":
                job = load("workflow/contact_monitor")
                assembly = job["inputs"]["assembly"]
                assembly["frame"] = job["steps"][1]["case"]["frame"] = data["placement"]["target_frame"]
                data["calculations"] = load("analysis/beam_series")["calculations"]
                assembly["beams"] = dict(scan=data)
                for stage in assembly["stages"]:
                    stage.pop("heaters")
                job["source"] = "Synthetic beam on two clamped pads"
                data = job
            if key == "workflow/instrument_tensor":
                data = load("workflow/instrument_bulk")
                job = data["inputs"]["assembly"]["instrument"]
                job["source"] = data["source"] = "Synthetic directional temperature-sensitive absorption"
                job["scene"]["bulk"]["hot"].update(
                    temperature_K=[250, 300, 400],
                    absorption_per_m=[[[x, 0, 0], [0, x/2, 0], [0, 0, 2*x]] for x in (20, 50, 130)])
            if key == "workflow/instrument_bulk":
                data = load("workflow/instrument_mixed")
                job = data["inputs"]["assembly"]["instrument"]
                job["source"] = data["source"] = "Synthetic splitter with absorbing substrate"
                job["scene"]["bulk"] = dict(hot=dict(source="Synthetic", absorption_per_m=50.))
            if key == "workflow/instrument_mixed":
                data = load("workflow/instrument_jones")
                job = data["inputs"]["assembly"]["instrument"]
                job["source"] = data["source"] = "Synthetic partially polarized beam and splitter"
                for beam in job["schedule"][:2]:
                    beam.pop("jones_xyz")
                    x, y, _ = beam["directions"][0]
                    beam["coherency_xyz"] = [[
                        [[y*y/4, 0], [-x*y/4, 0], [0, 0]],
                        [[-x*y/4, 0], [x*x/4, 0], [0, 0]],
                        [[0, 0], [0, 0], [.75, 0]]]]
            if key == "workflow/instrument_jones":
                data = load("workflow/instrument_splitter")
                job = data["inputs"]["assembly"]["instrument"]
                job["source"] = data["source"] = "Synthetic circular input and polarizing splitter"
                job["scene"]["coatings"]["optic"]["channels"] = dict(
                    s=dict(transmittance=[.8, .8]), p=dict(transmittance=[.2, .2]))
                for beam in job["schedule"][:2]:
                    x, y, _ = beam["directions"][0]
                    beam["jones_xyz"] = [[[0., -y/2**.5], [0., x/2**.5], [2**-.5, 0.]]]
            if key == "workflow/instrument_splitter":
                data = load("workflow/instrument_scene")
                job = data["inputs"]["assembly"]["instrument"]
                job["source"] = data["source"] = "Synthetic transmitting plate and exit detector"
                job["path"] = [dict(observation="reference", responsivity_A_W=.5)]
                job["scene"]["coatings"] = dict(optic=dict(
                    model="table", source="Synthetic splitter", temperature_K=[290, 320],
                    absorptance=[.1, .1], transmittance=[.6, .6], reenter=True, substrate_n=1.5))
                for beam in job["schedule"][:2]:
                    beam.update(origins_m=[[-.005, .00645, .006]], power_W=[1.],
                                directions=[[1/1.01**.5, .1/1.01**.5, 0.]])
            if key == "workflow/instrument_coating":
                data = load("workflow/instrument_scene")
                job = data["inputs"]["assembly"]["instrument"]
                job["source"] = data["source"] = "Synthetic temperature-dependent mirror"
                job["scene"]["coatings"] = dict(optic=dict(
                    model="table", source="Synthetic opaque mirror", temperature_K=[290, 300, 320],
                    absorptance=[.2, .25, .35]))
            if key == "workflow/instrument_scene":
                data = load("workflow/instrument_path")
                assembly = data["inputs"]["assembly"]
                job = assembly["instrument"]
                job["source"] = data["source"] = "Synthetic nearest-hit scene with black baffle"
                job["scene"] = dict(stops=["baffle"], max_hits=8)
                from copy import deepcopy
                body = assembly["bodies"]["baffle"] = deepcopy(assembly["bodies"]["cold"])
                body["mesh"]["length_m"] = .0002
                body["mesh"]["placement"]["origin_m"] = [-.003, .009, .005]
                assembly["thermal"]["initial_K"]["baffle"] = 300
                assembly["observations"]["baffle"] = dict(face=["baffle", "mount"], datum=["hot", "mount"])
            if key == "workflow/instrument_path":
                from copy import deepcopy
                for name, template, origin in (("relay", "cold", [-.01, .01, 0]),
                                               ("sensor", "hot", [0, .011, 0])):
                    body = data["bodies"][name] = deepcopy(data["bodies"][template])
                    placement = body["mesh"].setdefault("placement", dict(
                        local_frame="pad", axes=[[1, 0, 0], [0, 1, 0], [0, 0, 1]]))
                    placement["origin_m"] = origin
                    data["thermal"]["initial_K"][name] = 300
                    data["observations"][name] = dict(face=[name, "mount"], datum=["hot", "mount"])
                job = data["instrument"]
                job["source"] = "Synthetic two-mirror path and absorbing detector"
                job["path"] = [dict(observation="relay", absorptance=.2),
                               dict(observation="sensor", responsivity_A_W=.5)]
                for light in job["schedule"][:2]:
                    light.update(origins_m=[[-.005, y, .006] for y in (.001, .004, .012, -.0015)],
                                 directions=[[1/(1+y*y)**.5, y/(1+y*y)**.5, 0]
                                             for y in (.5, .5, .5, .4)],
                                 power_W=[.8, .2, .5, .4])
                data = dict(source=job["source"], inputs=dict(assembly=data), steps=[
                    dict(name="mount", analysis="import_contact", case="inputs/assembly")])
            if key == "workflow/instrument":
                job = load("workflow/contact_monitor")
                job["steps"].append(data)
                data = job
            if key == "workflow/contact_monitor":
                assembly = load("analysis/tie_pulse")
                assembly["materials"]["pad"]["alpha_per_K"] = 2e-5
                assembly["observations"]["reference"] = dict(face=["cold", "mount"], datum=["hot", "joint"])
                data = dict(source=data["case"]["source"], inputs=dict(assembly=assembly), steps=[
                    dict(name="mount", analysis="import_contact", case="inputs/assembly"), data])
            if key == "workflow/scan_monitor":
                job = load("workflow/scan")
                job["steps"].append(data)
                data = job
            if key == "workflow/vibration_monitor":
                drive = load("analysis/nodal_history")
                data = dict(source=drive["source"], inputs=dict(drive=drive), steps=[
                    dict(name="motion", case="inputs/drive", analysis="base_history"), data])
            if key == "workflow/mounts":
                data = data["base"]
            if key == "workflow/beam":
                data = dict(source=data["calculation"]["input"]["source"], inputs=dict(job=data), steps=[
                    dict(name="beam", analysis="beam_face", case="inputs/job"),
                    dict(name="heat", case="steps/beam/fields/case")])
            if key == "workflow/table_heat":
                table = load("optical_table")
                for pad in table["stages"][0]["pads"].values():
                    pad["child_fraction"] = .6
                drive = table["harmonic"][1]
                table["harmonic"] = [drive]
                for vector in drive["floor_m"].values():
                    for part in vector:
                        part[2] *= 100
                data["inputs"]["table"] = table
            if key == "workflow/hot_readout":
                data.pop("vibration")
                data["observations"]["reference"] = dict(face=["cold","mount"],datum=["hot","joint"])
                data["pulse_export"] = dict(stage=1,materials={"pad":dict(viscous_s=1e-7,
                    E_Pa=dict(K=[250.,350.],values=[1.5e9,.5e9]))},
                    segments=[dict(dt_s=2e-6,angular_rad_s2=[0.,0.,1e4 if i<5 else -1e4],
                                   base_m_s2=[0.,0.,100. if i<5 else -100.]) for i in range(11)])
                detector = load("workflow/rocking_pulse")["steps"][-1]["case"]
                detector.update(frame=data["frame"])
                data = dict(source="Synthetic tagged assembly on a rocking base",inputs=dict(mount=data),
                    steps=[dict(name="mount",case="inputs/mount",analysis="import_contact"),
                           dict(name="pulse",case="steps/mount/fields/pulse",analysis="solid_pulse"),
                           dict(name="detector",case=detector,bind=dict(
                               near="steps/pulse/fields/inertial_observations/optic",
                               far="steps/pulse/fields/inertial_observations/reference"))])
            if key in ("workflow/release","workflow/slip_readout"):
                data["steps"] = data["steps"][:2]
                data["release"] = dict(body="shoe",rho_kg_m3=2700.,viscous_s=1e-6,
                                       segments=[dict(dt_s=1e-6) for _ in range(20)])
                data = dict(source="Synthetic shoe after abrupt seat removal",inputs=dict(assembly=data),
                            steps=[dict(name="seat",analysis="follower_solid",case="inputs/assembly"),
                                   dict(name="release",analysis="solid_pulse",case="steps/seat/fields/pulse")])
            if key == "workflow/slip_readout":
                assembly = data["inputs"]["assembly"]
                assembly["bodies"]["shoe"]["material"]["alpha_per_K"] = 2e-5
                assembly["release"].update(sparse_modes=0,observations={
                    "near":dict(face=["shoe","x-"],datum=["shoe","z+"]),
                    "far":dict(face=["shoe","x+"],datum=["shoe","z+"])})
                detector = load("workflow/hot_readout")["steps"][-1]["case"]
                detector.update(origin_m=[-.01,.005,.012],frame=assembly["geometry"]["frame"])
                data["steps"].append(dict(name="detector",case=detector,bind={
                    face:"steps/release/fields/inertial_observations/"+face for face in ("near","far")}))
            if key == "workflow/coupon":
                data = dict(source=data["source"], inputs=dict(part=data), steps=[
                    dict(name="mesh", analysis="import_solid", case="inputs/part"),
                    dict(name="static", case="steps/mesh/fields/case"),
                    dict(name="vibration", case="steps/mesh/fields/unloaded")])
            return data, mode, analysis
    raise ValueError(f"unknown example {name!r}, see --list-examples")


def load(name):
    """Return an independent editable JSON input."""
    return _lookup(name)[0]


def solve(name):
    """Run the example through the same installed entry point as an external input."""
    case, mode, analysis = _lookup(name)
    if mode == "workflow":
        from .workflow import solve as workflow
        return workflow(**case)
    return run(case, analysis)

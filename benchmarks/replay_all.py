"""Compare installed named CLI analyses with recorded API fields and replayed readings."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

if __package__:
    from ._installed import revision_for
    from .replay_studies import ROOT, CASES
else:
    from _installed import revision_for
    from replay_studies import ROOT, CASES


def fixtures(generate):
    """Enumerate all analysis inputs without requiring a CLI in discovery tests."""
    def study(name):
        return json.loads((ROOT/"studies"/(name+".json")).read_text(encoding="utf8"))

    models = {method:(study(name), key, unit) for name,method,key,unit in CASES}
    sweep = study("base_sweep")
    sweep.pop("counts")
    models.update(
        stage_hot_reference=(study("stage_hot_reference"), "samples/0/delta_tension_N/0", "N"),
        coolant_waves=(study("coolant_waves"), "history/0/jacket/tanks/mean/position_m/0", "m"),
        pupil_pose=(study("pupil_pose"), "shift_m/2", "m"),
        return_ports=(study("return_ports"), "combined/collected_W/0", "W"),
        etalon=(study("etalon"), "absorbed_W", "W"),
        parallel_cycle=(study("parallel_cycle"), "steps/0/port_in_m3/0", "m3"),
        stage_cycles=(study("stage_cycles"), "last/motion/samples/1/pose_m_rad/0/0", "m"),
        line_cycle=(study("line_cycle"), "steps/0/liquid_m3", "m3"),
        partition_history=(study("partition_history"), "totals/after_J", "J"),
        follower_wear=(study("follower_wear"), "history/0/cuts/shoe/removed_m3", "m3"),
        cad_reshape=(study("cad_reshape"), "after_J", "J"),
        follower_remesh=(study("follower_remesh"), "after/restart/cumulative_slip_J", "J"),
        hot_etalon=(study("hot_etalon"), "absorbed_J", "J"),
        event_pulse=(study("event_pulse"), "steps/0/events/0/bracket_s/1", "s"),
        follower_solid=(study("follower_solid"), "history/0/contact/bodies/shoe/force_N/2", "N"),
        solid_pulse=(study("solid_pulse"), "steps/1/switch_J", "J"),
        rebuild_p1=(study("rebuild_p1"), "after_J", "J"),
        coherent_return=(study("coherent_return"), "waves/input_W", "W"),
        freeze_motion=(study("freeze_motion"), "record/coefficient_m_K/0", "m/K"),
        score_motion=(study("score_motion"), "rmse_m", "m"),
        hot_modes=(study("hot_modes"), "states/0/frequency_Hz/0", "Hz"),
        follower_contact=(study("follower_contact"), "history/0/bodies/shoe/force_N/2", "N"),
        aperture_waves=(study("aperture_waves"), "reverse/signed_W", "W"),
        curved_contact=(study("curved_contact"), "history/0/contact_W", "W"),
        solid_loop=(study("solid_loop"), "bodies/plate/temperature_K/0", "K"),
        sealed_tank=(study("sealed_tank"), "steps/0/gas_Pa", "Pa"),
        return_wave=(study("return_wave"), "phase_rad/0/0", "rad"),
        thermal_loop=(study("thermal_loop"), "temperature_K/4", "K"),
        wear_study=(study("wear_study"), "summary/0/seats/1/force_N/2", "N"),
        mirror_transient=(study("mirror_transient"), "steps/2/cooling/network/flow_m3_s/0/0", "m³/s"),
        layer_cooling=(study("layer_cooling"), "return_tanks/tank/1/level_m", "m"),
        quadratic_heat=(study("quadratic_heat"), "history/1/contact_W/0", "W"),
        raw_motion=(study("raw_motion"), "rmse_m", "m"),
        specimen_motion=(study("specimen_motion"), "rmse_m", "m"),
        stop_starts=(generate("shoe_branches", "--emit"), "pairs/0/peak_difference_K", "K"),
        probe_intervals=(generate("probe_intervals"), "runs/0/length_K", "K"),
        probe_resets=(study("probe_resets"), "covered_pairs/0", "1"),
        probe_events=(study("probe_events"), "scenarios/0/prediction/covered_pairs/0", "1"),
        area_history=(study("area_history"), "sensors/1/mean_m", "m"),
        angle_stability=(study("angle_stability"), "averages/0/differential_deviation_rad/0/1", "rad"),
        temperature_duration=(study("temperature_duration"), "union/duration_s/0", "s"),
        thermal_slopes=(study("thermal_slopes"), "maximum/duration_s/1", "s"),
        patch_motion=(study("patch_motion"), "relative/mean_m/2", "m"),
        patch_array=(study("patch_array"), "sensors/side/relative/mean_m/0", "m"),
        patch_placement=(generate("patch_drift"), "drift/projections/opening/mean_m", "m"),
        patch_strain=(study("patch_strain"), "mean_strain", "1"),
        base_gauges=(generate("base_gauges"), "pairs/axial/sampled/indicated_strain", "1"),
        solid_gauges=(generate("solid_readings"), "gauges/side/pose/mean_m/1", "m"),
        coherent_exposure=(study("coherent_exposure"), "error/variance_m2", "m²"),
        paired_exposure=(study("paired_exposure"), "error/mean_m", "m"),
        tank_scale=(generate("tank_scale", "--anchors"), "anchors/mean/2", "J"),
        stop_patch=(generate("stop_patch"), "heat_W", "W"),
        stop_bath=(generate("stop_bath"), "compression_N", "N"),
        variants=(study("stop_variants"), "rows/1/delta/load_N", "N"),
        frontier=(study("bracket_frontier"), "designs/4mm/worst/peak/value", "K"),
        sparse_sweep=(dict(sweep, observe=[1]), "direct/relative_real_m/0/0/2", "m"),
        sparse_history=(dict(study("base_pulse"), observe=[1]), "strain_J/1", "J"),
        electrothermal=(generate("heater_feedback"), "iterations/0/power_W", "W"),
        calorimetry=(study("calorimetry"), "coolant_J/0", "J"),
        exchanger=(study("exchanger"), "exchanged_W", "W"),
        import_solid=(study("import_solid"), "case/metadata/patches/clamp/area_m2", "m²"),
        bench=(study("recovery_pulse"), "end_s", "s"),
        remesh=(study("remesh"), "observations/spot/change_m/2", "m"),
        contact_chart=(study("contact_chart"), "ledger/common_new/enthalpy_J", "J"),
        layer_contact=(study("layer_contact"), "summary/0/heat_down_W/1", "W"),
        beam_face=(study("beam_face"), "mapping/mapped_W", "W"),
        beam_series=(study("beam_series"), "total_absorbed_J", "J"),
        workflow=(study("assembly_workflow"), "steps/surface/fields/temperature_K/3", "K"),
        import_contact=(generate("import_pads"), "result/history/0/resultants/0/force_N/0", "N"),
        import_loads=(generate("import_loads"), "result/temperature_K/1", "K"),
        panel_partition=(study("panel_partition"), "fractions/bead/0", "1"),
        panel_jump=(study("panel_jump"), "first_overlap/0", "1"),
        sliding_refinement=(generate("pad_switching", "--emit", "1", "--study"),
                            "delta_dissipation_J", "J"),
        modal_design=(generate("array_layouts", "--emit"), "layouts/tip/leakage_gain", "1"),
        window_survey=(generate("window_survey"), "chi_square", "1"),
        ensemble=(generate("support_ensemble", "--emit"), "mean/0", "N/m"))
    return models


def check(destination=None):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1")
    env.pop("PYTHONPATH", None)
    cli = Path(sys.executable).parent/("os-physics.exe" if os.name == "nt" else "os-physics")
    with TemporaryDirectory() as tmp:
        revision = revision_for(ROOT, tmp, env)
        def invoke(*args, data=None):
            raw = subprocess.check_output(args, input=json.dumps(data) if data is not None else None,
                                          cwd=tmp, env=env, text=True)
            return json.loads(raw)

        def generate(name, *args):
            return invoke(sys.executable, ROOT/"benchmarks"/(name+".py"), *args)

        models = fixtures(generate)
        advertised = invoke(cli, "--list-analyses")
        if set(advertised) != set(models):
            raise RuntimeError(f"check analysis coverage or installation: {set(advertised)^set(models)}")
        if destination is not None:
            destination = Path(destination).resolve()
            destination.mkdir()
        script = """import json,sys
from os_physics.project import record,replay
case,method,revision,key,unit = json.load(sys.stdin)
data=record(case, source='synthetic installed check', revision=revision, analysis=method,
            readings={key:dict(unit=unit,absolute=0)})
report=replay(json.loads(json.dumps(data)))
print(json.dumps([data,report],allow_nan=False))
"""
        for method, (case, key, unit) in models.items():
            fields = invoke(cli, "--analysis", method, "-", data=case)
            record, replay = invoke(sys.executable, "-c", script,
                                   data=[case,method,revision,key,unit])
            if fields != record["fields"] or not replay["within"]:
                raise RuntimeError(f"installed CLI/API or replay mismatch for {method}")
            if destination is not None:
                with (destination/(method+".json")).open("x", encoding="utf8") as f:
                    json.dump(record, f, allow_nan=False)
            print(json.dumps(dict(method=method, revision=revision, readings=replay["readings"])))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", type=Path, help="new directory for successful project records")
    check(parser.parse_args().save)

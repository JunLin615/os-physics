"""Round-trip SI engineering cases and check stored readings on replay."""
from fractions import Fraction
import inspect
import json
import math
from pathlib import Path
import platform
import re
import os
from importlib.metadata import version
from . import solve
from .study import read


def _unique(pairs):
    result = {}
    for k,v in pairs:
        if k in result:
            raise ValueError(f"duplicate JSON key {k!r}")
        result[k] = v
    return result


def loads(raw):
    """Reject duplicated inputs rather than silently discarding physical data."""
    data = json.loads(raw, object_pairs_hook=_unique)
    json.dumps(data, allow_nan=False)
    return data


def _linear_algebra_build(module):
    """Extract only recognized package identifiers from optional build metadata."""
    config = getattr(getattr(module, "__config__", None), "CONFIG", None)
    deps = config.get("Build Dependencies") if isinstance(config, dict) else None
    allowed = ("blas", "lapack", "openblas", "scipy-openblas", "mkl", "accelerate",
               "blis", "flexiblas", "atlas")
    result = {}
    for key in ("blas", "lapack"):
        dep = deps.get(key) if isinstance(deps, dict) else None
        name = dep.get("name") if isinstance(dep, dict) else None
        if not isinstance(name, str) or name.lower() not in allowed:
            result[key] = None
            continue
        number = dep.get("version")
        if not isinstance(number, str) or not re.fullmatch(
                r"[0-9]{1,6}(?:[.][0-9]{1,6}){0,5}(?:[.]?dev[0-9]{0,6})?", number):
            number = None
        result[key] = dict(name=name.lower(), version=number)
    return result


def _environment():
    import numpy
    import scipy

    # Keep host names, installation paths and arbitrary environment values
    # out of records. A request is not proof of the active thread count.
    threads = {}
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        value = os.getenv(key)
        if value is not None:
            valid = value.isascii() and value.isdecimal() and len(value) <= 9
            threads[key] = int(value) if valid else None
    # Never store arbitrary strings supplied by the caller's environment.
    core = os.getenv("OPENBLAS_CORETYPE")
    known = {"haswell", "skylakex", "zen", "sandybridge", "nehalem", "cooperlake",
             "sapphirerapids", "armv8", "cortexa72", "neoversen1", "neoversev1"}
    dispatch = {} if core is None else {
        "OPENBLAS_CORETYPE": core.lower() if core.isascii() and core.lower() in known else None}
    return dict(dispatch_requests=dispatch, python=platform.python_version(), implementation=platform.python_implementation(),
                system=platform.system(), machine=platform.machine(), thread_requests=threads,
                linear_algebra_build=dict(numpy=_linear_algebra_build(numpy),
                                          scipy=_linear_algebra_build(scipy)),
                numpy=version("numpy"), scipy=version("scipy"), mpmath=version("mpmath"))


def _methods():
    from . import instrument, hydraulic, quadratic_heat, lens_cooling, curved_contact, aperture_waves
    from .study import compare, frontier
    from .holdout import specimen_motion, freeze_motion, score_motion
    from .metrology import raw_motion
    from .workflow import solve as workflow
    from . import solid_gauges, solid_loop
    from . import sealed_tank, return_wave
    from . import rebuild_p1, hot_modes, follower_solid, solid_pulse
    from . import follower_contact, photothermal_return
    from . import etalon, hot_etalon, event_pulse, cad_shared, follower_remesh
    from . import partition_edit, follower_wear, line_cycle, parallel_cycle, stage_cycles
    from . import angle_stability
    from .photonics import beam_face, beam_series
    from . import gmsh, import_loads, panel_partition, panel_jump
    from .polynomial_exposure import temperature_duration
    from . import thermal_slopes
    from . import remesh, bench, contact_chart, layer_contact
    from . import stop_bath, stop_patch, stop_starts
    from . import area_response, exposure_sampling, patch_motion, probe_coverage, probe_resets, tank_scale
    from . import (base_response, calibrate, calorimetry, correlate, electrothermal, ensemble,
                   exchanger, identify, import_contact, modal_design, quality, sliding_study, window_survey)
    from . import pupil_pose, stage_hot_reference, coolant_waves
    return {"pupil_pose":pupil_pose.solve,
            "stage_hot_reference":stage_hot_reference.solve,
            "coolant_waves":coolant_waves.solve,
            "return_ports":photothermal_return.return_ports,
            "etalon":etalon.solve,
            "line_cycle":line_cycle.solve,
            "parallel_cycle":parallel_cycle.solve, "stage_cycles":stage_cycles.solve,
            "partition_history":partition_edit.sequence, "follower_wear":follower_wear.solve,
            "cad_reshape":cad_shared.reshape,
            "follower_remesh":follower_remesh.solve,
            "hot_etalon":hot_etalon.solve,
            "event_pulse":event_pulse.solve,
            "follower_solid":follower_solid.solve, "solid_pulse":solid_pulse.solve,
            "aperture_waves":aperture_waves.solve,
            "curved_contact":curved_contact.solve,
            "solid_loop":solid_loop.solve,
            "rebuild_p1":rebuild_p1.solve, "hot_modes":hot_modes.solve,
            "follower_contact":follower_contact.solve, "coherent_return":photothermal_return.coherent_return,
            "sealed_tank":sealed_tank.solve, "return_wave":return_wave.solve,
            "thermal_loop":lens_cooling.thermal_loop,
            "wear_study":layer_contact.wear_study,
            "mirror_transient":instrument.mirror_transient,
            "layer_cooling":hydraulic.couple,
            "quadratic_heat":quadratic_heat.solve,
            "raw_motion": raw_motion, "specimen_motion": specimen_motion,
            "freeze_motion":freeze_motion, "score_motion":score_motion,
            "stop_patch": stop_patch.solve, "stop_bath": stop_bath.solve, "variants": compare, "frontier": frontier, "sparse_history": base_response.sparse_history, "sparse_sweep": base_response.sparse_sweep,
               "stop_starts": stop_starts.compare,
               "probe_intervals": probe_coverage.intervals, "tank_scale": tank_scale.solve,
               "probe_resets": probe_resets.solve,
               "probe_events": probe_resets.events,
               "temperature_duration": temperature_duration,
               "thermal_slopes": thermal_slopes.solve,
               "area_history": area_response.history,
               "angle_stability": angle_stability.solve,
               "patch_motion": patch_motion.solve,
               "patch_array": patch_motion.array_history,
               "patch_placement": patch_motion.placement_study,
               "patch_strain": patch_motion.strain,
               "base_gauges": solid_gauges.base_gauges,
               "solid_gauges": solid_gauges.solve,
               "coherent_exposure": exposure_sampling.coherent,
               "paired_exposure": exposure_sampling.paired,
               "electrothermal": electrothermal.solve,
               "exchanger": exchanger.solve,
               "calorimetry": calorimetry.solve,
               "import_contact": import_contact.solve,
               "import_solid": gmsh.import_solid,
               "remesh": remesh.solve,
               "contact_chart": contact_chart.solve,
               "layer_contact": layer_contact.solve,
               "bench": bench.solve,
               "beam_face": beam_face,
               "beam_series": beam_series,
               "workflow": workflow,
               "import_loads": import_loads.solve,
               "panel_partition": panel_partition.solve,
               "panel_jump": panel_jump.solve,
               "sliding_refinement": sliding_study.compare,
               "modal_design": modal_design.solve,
               "window_survey": window_survey.solve,
               "ensemble": ensemble.solve, "identify": identify.solve, "calibrate": calibrate.solve,
               "correlate": correlate.correlate, "quality": quality.compare,
               "base_sweep": base_response.sweep, "base_history": base_response.history}


def analyses():
    """List input signatures for replayable analysis methods."""
    return {name: str(inspect.signature(method)) for name, method in _methods().items()}


def _extensions():
    # Keep optional engines out of the standalone replay-all contract.
    from . import facet_paths, pupil_train, thermal_relay
    return {"thermal_relay": (thermal_relay.solve, ["os_render","os_photonics","shapely"]),
            "facet_paths": (facet_paths.solve, ["os_render"]),
            "pupil_train": (pupil_train.solve, ["os_render","os_photonics"])}


def extensions():
    """Report optional workflow methods without importing external engines."""
    from importlib.util import find_spec
    return {name: dict(signature=str(inspect.signature(method)), modules=modules,
                       missing=[m for m in modules if find_spec(m) is None])
            for name,(method,modules) in _extensions().items()}


def run(case, analysis=None):
    """Run a model or a named analysis without writing a project."""
    if analysis is None:
        return solve(case)
    if not isinstance(case, dict):
        raise ValueError("analysis needs an object of named inputs")
    methods = _methods()
    if analysis not in methods:
        optional = _extensions()
        if analysis not in optional:
            raise ValueError(f"unknown analysis, choose from {[*methods,*optional]}")
        method, _ = optional[analysis]
        missing = extensions()[analysis]["missing"]
        if missing:
            raise ValueError(f"{analysis} needs importable modules {missing}")
        return loads(json.dumps(method(**case), allow_nan=False))
    fields = methods[analysis](**case)
    return loads(json.dumps(fields, allow_nan=False))


def record(case, *, source, revision, readings, analysis=None):
    """Store caller-supplied provenance alongside inputs, fields and scalar tolerances."""
    if not all(isinstance(s,str) and s.strip() for s in (source,revision)) or not readings:
        raise ValueError("provide source, revision and reading tolerances")
    # Normalize JSON keys before solving, including fixed temperature node numbers.
    case = loads(json.dumps(case, allow_nan=False))
    fields = run(case, analysis)
    data = dict(format="os-physics/project-1", case=case, fields=fields,
                source=source, revision=revision, environment=_environment(), readings=readings)
    if analysis is not None:
        data.update(format="os-physics/project-2", analysis=analysis)
    _compare(data, fields)
    return data


def _compare(data, fields):
    rows = {}
    for key,spec in data["readings"].items():
        stored,current = read(data["fields"],key),read(fields,key)
        tolerance = spec["absolute"]
        if (not isinstance(spec["unit"], str) or not spec["unit"].strip()
                or not all((isinstance(v, int) and not isinstance(v, bool))
                           or (isinstance(v, float) and math.isfinite(v))
                           for v in (stored,current,tolerance)) or tolerance<0):
            raise ValueError(f"{key} requires finite scalar readings, units and absolute tolerance")
        # Subtract the represented numbers before rounding for display.
        delta = Fraction(current) - Fraction(stored)
        try:
            display = int(delta) if type(current) is type(stored) is int else float(delta)
        except OverflowError:
            display = None
        rows[key] = dict(stored=stored, current=current, difference=display,
                         unit=spec["unit"], absolute=tolerance, within=abs(delta) <= Fraction(tolerance))
    if not rows:
        raise ValueError("specify at least one reading")
    return rows


def replay(data):
    """Rerun a saved case. Compare only selected outputs."""
    analysis = data.get("analysis")
    if data["format"] == "os-physics/project-2":
        if not analysis:
            raise ValueError("project-2 requires a named analysis")
    elif data["format"] != "os-physics/project-1" or analysis is not None:
        raise ValueError("unsupported project format")
    rows = _compare(data, run(data["case"], analysis))
    return dict(analysis=analysis, readings=rows, within=all(row["within"] for row in rows.values()),
                source=data["source"], recorded_revision=data["revision"],
                recorded_environment=data["environment"], environment=_environment())


def replay_analyses(directory, *, field_changes=False):
    """Recompute every installed analysis from an exported project directory."""
    root = Path(directory)
    expected = set(analyses())
    present = {p.stem for p in root.glob("*.json") if p.is_file()}
    report = dict(missing=sorted(expected-present), unexpected=sorted(present-expected),
                  environment=_environment(), results={})
    revisions = set()
    for name in sorted(expected & present):
        row = report["results"][name] = {}
        try:
            data = loads((root/(name+".json")).read_text(encoding="utf8"))
            if (not isinstance(data, dict) or data.get("format") != "os-physics/project-2"
                    or data.get("analysis") != name):
                raise ValueError("expected a named project matching the file stem")
            revision = data["revision"]
            if not isinstance(revision, str) or not revision.strip():
                raise ValueError("missing source revision")
            revisions.add(revision)
            row.update(recorded_revision=revision, recorded_environment=data["environment"])
            fields = run(data["case"], name)
            # Python container equality silently equates True and 1.
            from .field_changes import compare
            changes = compare(data["fields"], fields)
            row["fields_equal"] = not changes
            if field_changes:
                row["changes"] = changes
            row["readings"] = _compare(data, fields)
            row["within"] = all(r["within"] for r in row["readings"].values())
        except (KeyError, ValueError, IndexError, RuntimeError, OSError, ArithmeticError,
                TypeError, AttributeError) as exc:
            row["unresolved"] = str(exc)
    report["revisions"] = sorted(revisions)
    report["complete"] = (present == expected and len(revisions) == 1
                          and all(r.get("fields_equal") and r.get("within")
                                  for r in report["results"].values()))
    return report


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("--record",type=Path,help="new project file")
    parser.add_argument("--settings",type=Path,help="source, revision and reading criteria JSON")
    parser.add_argument("--revision",help="record the actual source revision")
    parser.add_argument("--check-analyses", action="store_true",
                        help="check a directory exported by benchmarks/replay_all.py")
    parser.add_argument("--field-changes", action="store_true",
                        help="show changed paths in --check-analyses without relaxing criteria")
    args = parser.parse_args()
    if args.field_changes and not args.check_analyses:
        parser.error("--field-changes requires --check-analyses")
    try:
        if args.check_analyses:
            if args.record or args.settings or args.revision is not None:
                parser.error("--check-analyses takes only the input directory")
            result = replay_analyses(args.input, field_changes=args.field_changes)
            print(json.dumps(result, allow_nan=False))
            if not result["complete"]:
                raise SystemExit(1)
            return
        data = loads(args.input.read_text(encoding="utf8"))
        if args.record and args.settings:
            settings = loads(args.settings.read_text(encoding="utf8"))
            if args.revision:
                settings["revision"] = args.revision
            blob = json.dumps(record(data,**settings), allow_nan=False, ensure_ascii=False)
            with args.record.open("x",encoding="utf8") as stream:
                stream.write(blob+"\n")
        elif args.record or args.settings:
            parser.error("specify --record and --settings together")
        else:
            result = replay(data)
            print(json.dumps(result, allow_nan=False))
            if not result["within"]:
                raise SystemExit(1)
    except (KeyError, TypeError, ValueError, IndexError, RuntimeError, OSError, ArithmeticError, AttributeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

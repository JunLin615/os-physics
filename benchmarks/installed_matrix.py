"""Capture the fixed 90 installed examples or compare their complete outputs."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from os_physics.field_changes import compare
from os_physics.project import loads

if __package__:
    from ._installed import revision_for
else:
    from _installed import revision_for


NAMES = """
axial_array axial_bank axial_bank_cycle axial_cycle axial_plane axial_profile
axial_snapshot axial_stop axial_sweep axial_tilt axial_touch axial_windows clock_checks
clock_labels detector_settling fin_codes fin_contact fin_delay fin_flag fin_gate
fin_gate_range fin_impedance fin_lag fin_lag_change fin_lag_range fin_loaded fin_pair
fin_phasor_range fin_quantum fin_sensor fin_side fin_timed fin_timed_range fin_timing
fin_tones fin_width fin_wire fin_wire_mass guide_foundation guide_profile guide_section
guide_slab guide_split guide_strip held_clock monitor_bracket monitor_change pair_heat
pair_impulse pair_work refresh_band refresh_clock refresh_gaps refresh_history refresh_hold
refresh_period refresh_scan refresh_slew settling slip_work stop_bounds stop_chord
stop_gap_range stop_guide stop_guide_gradient stop_guide_path stop_motion
stop_motion_center stop_rates stop_reach stop_shift thermal_overlap thermal_pulses
thermal_readout thermal_regions thermal_solid thermal_waveform type_t type_t_calibration
type_t_change type_t_common type_t_conversion type_t_drift type_t_shift type_t_trigger
type_t_window fin_clock fin_storage force_gates slip_timing
""".split()


def capture(root):
    paths = [root/"examples"/(name+".json") for name in NAMES]

    def inputs():
        return [[name, sha256(path.read_bytes()).hexdigest()]
                for name, path in zip(NAMES, paths, strict=True)]

    manifest = inputs()
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    env.pop("PYTHONPATH", None)
    with TemporaryDirectory() as tmp:
        head = revision_for(root, tmp, env)
        if head.endswith("-dirty"):
            raise ValueError("use a clean checkout")
        metadata = subprocess.check_output([sys.executable, "-c",
            "import numpy,scipy,mpmath,sys,json; print(json.dumps([sys.version,"
            "*[(m.__version__,m.__file__) for m in (numpy,scipy,mpmath)]]))"],
            cwd=tmp, env=env, text=True)
        cli = Path(sys.executable).with_name("os-physics")
        raw = subprocess.check_output([sys.executable, "-Werror", cli, *paths],
                                      cwd=tmp, env=env, text=True)
        if inputs() != manifest or revision_for(root, tmp, env) != head:
            raise RuntimeError("inputs or installation changed during capture")
    rows = [loads(line) for line in raw.splitlines()]
    record = dict(revision=head, inputs=manifest, runtime=json.loads(metadata), results=rows)
    check(record)
    return record


def check(record):
    if ([name for name, _ in record["inputs"]] != NAMES or
            len(record["results"]) != len(NAMES) or
            not all(isinstance(row, dict) for row in record["results"])):
        raise ValueError("expected the fixed ordered examples and one object per input")
    json.dumps(record["results"], allow_nan=False)


def matrix(records):
    """Cumulative exact intersections, preserving every discrepancy versus the first."""
    if len(records) < 2:
        raise ValueError("supply a reference and at least one comparison")
    reference = records[0]
    check(reference)
    common = set(NAMES)
    stacks = []
    for record in records[1:]:
        check(record)
        if any(record[k] != reference[k] for k in ("revision", "inputs")):
            raise ValueError("different checkout revision or inputs")
        changes = {}
        for name, a, b in zip(NAMES, reference["results"], record["results"], strict=True):
            diff = compare(a, b)
            if diff:
                changes[name] = diff
                common.discard(name)
        stacks.append(dict(runtime=record["runtime"], changes=changes,
                           fields_equal=len(NAMES)-len(changes), cumulative_equal=len(common)))
    return dict(revision=reference["revision"], reference=reference["runtime"], stacks=stacks,
                common=[name for name in NAMES if name in common])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--capture", type=Path)
    modes.add_argument("--compare", type=Path, nargs="+")
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    if args.capture:
        data = capture(args.root.resolve())
        with args.capture.open("x", encoding="utf8") as output:
            json.dump(data, output, allow_nan=False)
    else:
        report = matrix([loads(path.read_text(encoding="utf8")) for path in args.compare])
        print(json.dumps(report, allow_nan=False))
        sys.exit(int(len(report["common"]) != len(NAMES)))

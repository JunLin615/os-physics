"""Refit four modal-panel / wire controls for the synthetic #685 readout."""
import argparse
from fractions import Fraction
import json

from os_physics.panel_partition import _range
from .panel_common_calibration import study as calibrate
from .panel_joint_readout import calibration_slopes, joint


PAIRS = {"base": (0, 2), "modal": (1, 2), "wire": (0, 3), "both": (1, 3)}


def contrasts(bounds):
    """Enclose signed differences of optimized radii, retaining missing controls."""
    def difference(positive, negative):
        keys = positive + negative
        missing = [k for k in PAIRS if k in keys and "root_model_K" not in bounds[k]]
        if missing:
            return dict(unresolved=missing)
        lo = hi = Fraction(0)
        for k in keys:
            a, b = map(Fraction, bounds[k]["root_model_K"])
            if a > b:
                raise ValueError("reversed root enclosure")
            lo += a if k in positive else -b
            hi += b if k in positive else -a
        return _range([lo, hi])

    return dict(modal_K=difference(["modal"], ["base"]),
                wire_K=difference(["wire"], ["base"]),
                joint_change_K=difference(["both"], ["base"]),
                interaction_K=difference(["both", "base"], ["modal", "wire"]))


def controls(records):
    """Only modal counts or wire cells may vary within each refinement pair."""
    if len(records) != 4:
        raise ValueError("expected modal, refined modal, Q2, refined wire")
    grids = []
    for index, record in enumerate(records):
        if any(record[k] != records[0][k] for k in (
                "observations_K", "allowance_K", "clock_s", "timestamp_s", "jitter_s")):
            raise ValueError("different calibration observations or clocks")
        if len(record["fits"]) != 2:
            raise ValueError("expected two contact hypotheses")
        grid = []
        for i, fit in enumerate(record["fits"]):
            if any(fit[k] != records[0]["fits"][i][k]
                   for k in ("lag_s", "depth_contrast", "wire_J_K")):
                raise ValueError("different contact hypotheses")
            if ("q2" in fit) != (index >= 2):
                raise ValueError("wrong grid family")
            grid.append((fit["q2"], fit["cells"]) if index >= 2 else (fit["ny"], fit["nz"]))
        if grid[0] != grid[1]:
            raise ValueError("different grids within a control")
        grids.append(grid[0])
    a, ma, b, wb = grids
    if a == ma or any(x > y for x, y in zip(a, ma)):
        raise ValueError("expected increasing modal resolution")
    if b[0] != wb[0] or b[1] >= wb[1]:
        raise ValueError("refine only the wire on the same Q2 panel")
    pulses = [r["pulse"] for r in records if "pulse" in r]
    for pulse in pulses[1:]:
        if any(pulse[k] != pulses[0][k] for k in (
                "times_s", "models", "jump_s", "off_s", "jitter_s", "lag_drift_s",
                "cap", "relative", "allowance_K")):
            raise ValueError("different pulse schedules or gains")
    return dict(modes=[a, ma], q2=b[0], wire_cells=[b[1], wb[1]])


def study(records, divisions=16, *, exclusions=None, pair_controls=False):
    if type(divisions) is not int or divisions < 1:
        raise ValueError("expected positive tangent count")
    grids = controls(records)
    slope = max(max(calibration_slopes(f["depth_contrast"]).values())
                for f in records[0]["fits"])
    options = dict(offset=.00015, jumps=(.009, .008), fraction_allowance=0.,
                   neighborhood_radii=(5e-8, 5e-8, 1e-5, 5e-8, 1.00007503470284e-6),
                   spread_uncertainty=(9.8e-6, slope), calibration_step_K=9.029294081348021e-11,
                   causal=True, clock_rate=1e-9, shared_clock=True, log_time=True,
                   clock_drift=2e-8, direct_decay=True, spill_fraction=3e-6,
                   spill_peak_W_m2=9000., spill_rms_W_m2=5510., spill_imbalance_W=.03,
                   observations_K={.02: .391, .06: .453}, spill_energy_J=10e-9,
                   spill_windows=((0., .025, .5), (.025, .05, 1.)), shared_spill=divisions)
    if pair_controls:
        options["pair_controls"] = True
    if exclusions is not None:
        times = next((r["pulse"]["times_s"] for r in records if "pulse" in r), [])
        retained = set(times)-set(options["observations_K"])
        exclusions = set(exclusions)
        if not exclusions or not exclusions < retained:
            raise ValueError("exclude a nonempty proper subset of retained times")
        options["retained_sets"] = [sorted(retained)]
        options["retained_sets"].extend(sorted(retained-{t}) for t in sorted(exclusions))
        if len(exclusions) > 1:
            options["retained_sets"].append(sorted(retained-exclusions))
    runs, margins = {}, {}
    for name, indices in PAIRS.items():
        pair = [records[i] for i in indices]
        cal = {}
        try:
            cal = calibrate(pair)
            # The 20 microkelvin reserve screen and the zero-reserve
            # readout have distinct feasible sets. Use even failed screens
            # if the pure calibration columns were computed.
            result = joint(cal, pair, **options) if "tables_K" in cal else dict(
                unresolved=cal.get("unresolved", "missing calibration columns"))
        except ArithmeticError as exc:
            result = dict(unresolved=str(exc))
        runs[name] = dict(calibration=cal, readout=result)
        local = result.get("neighborhood", {}).get("causal", {})
        observed = local.get("shared_observed_holdout", {})
        first, second = observed.get("by_hypothesis", [{}, {}])
        margins[name] = dict(full=local.get("shared_spill", {}),
                             free=local.get("shared_holdout", {}),
                             observed_0=first, observed_1=second,
                             together=observed.get("together", {}))
    differences = {key: contrasts({k: v[key] for k, v in margins.items()})
                   for key in margins["base"]}
    status = [r.get("skipped", r.get("unresolved")) for r in records]
    return dict(grids=grids, options=options, input_status=status, runs=runs, differences=differences)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs=4, help="modal, finer modal, Q2, Q2 with finer wire")
    parser.add_argument("--divisions", type=int, default=16)
    parser.add_argument("--exclude-s", type=float, nargs="+",
                        help="repeat retained fits dropping these times singly and together")
    parser.add_argument("--pair-controls", action="store_true",
                        help="isolate retained comparisons sharing a grid or a hypothesis")
    args = parser.parse_args()
    inputs = []
    for path in args.files:
        with open(path, encoding="utf8") as source:
            inputs.append(json.load(source))
    output = study(inputs, args.divisions, exclusions=args.exclude_s, pair_controls=args.pair_controls)
    print(json.dumps(output, allow_nan=False))

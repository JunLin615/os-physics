"""Compare the saved paired motion's representative heat pulses with distributed bounds."""
import argparse
import json

from .shoe_partner_local_history import matched, study
from .shoe_partner_rebalance import weighted_snapshots


def compare(sample, bounds, share):
    """Signed distances outside each closed interval, with no extra tolerance."""
    ranges = {key: bounds[key] for key in ("storage_J", "shoe_mean_K", "shoe_change_y_K",
                                          "platen_mean_K", "platen_change_y_K")}
    for name, fraction in (("shoe", share), ("platen", 1-share)):
        ranges[name+"_source_J"] = [fraction*w for w in bounds["work_J"]]
    ranges["work_J"] = bounds["work_J"]
    values = dict(sample, work_J=sample["shoe_source_J"]+sample["platen_source_J"])
    result = {}
    for key, (low, high) in ranges.items():
        value = values[key]
        result[key] = dict(value=value, interval=[low, high],
                           outside=min(value-low, 0.)+max(value-high, 0.))
    return result


def audit(rows, report, *, resolution=8, divisions=4, panels=1):
    options = matched(report)
    last = report["history"][-1]
    if (not report["weighted"] or report["cap_chord"] or len(rows) != 5
            or [r["force_N"] for r in rows] != last["force_N"]
            or [r["platen"]["rotation_rad"] for r in rows] != last["rotation_rad"]
            or [r["pair_exceeded"] for r in rows] != last["pair_exceeded"]
            or rows[-1]["partner"]["resident"]["reentry"] != report["reentry"]):
        raise ValueError("expected the matching saved segment-pulse motion")
    settings = dict(report["inputs"])
    settings.pop("segment_pulses")
    insulated = settings.pop("insulated",False)
    midpoint = settings.pop("midpoint",False)
    steps = settings.pop("contact_steps", 1)
    # Rebuild from the supplied path even for reports that already include
    # pulse observations. Stored forces alone cannot identify the path.
    pulse = weighted_snapshots(rows, settings, contact_steps=steps, segment_pulses=True,
                               insulated=insulated, midpoint=midpoint)[-1]
    local = study(rows, **options, resolution=resolution, divisions=divisions, panels=panels)
    observations = [compare(sample, bounds, local["shoe_share"])
                    for sample, bounds in zip(pulse["pulse_history"], local["history"], strict=True)]
    return dict(converged=report["converged"], updated_N=last["updated_N"],
                update_K=last["update_K"], recorded_work_J=last["work_J"],
                replay_minus_recorded_J=pulse["work_J"]-last["work_J"],
                pulses=pulse, distributed=local, comparison=observations)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path")
    parser.add_argument("report")
    for name, default in (("resolution", 8), ("divisions", 4), ("panels", 1)):
        parser.add_argument("--"+name, type=int, default=default)
    args = vars(parser.parse_args())
    with open(args.pop("path"), encoding="utf8") as f:
        rows = json.load(f)
    with open(args.pop("report"), encoding="utf8") as f:
        report = json.load(f)
    print(json.dumps(audit(rows, report, **args), allow_nan=False))

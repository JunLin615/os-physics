"""Generate fixed-motion offline relaxation observations on the four-leg replay."""
import argparse
import json
import math
from pathlib import Path

from os_physics.project import loads
from .shoe_continuity import replay


def study(rows, *, recorded=False):
    events = []
    points = []
    for position, area, data in replay(rows):
        for exit_row, entry in zip(data["edges"], data["edges"][1:]):
            if (exit_row["kind"], entry["kind"]) != ("exit", "entry"):
                continue
            strokes = [r for r in data["strokes"] if r["leg"] == entry["leg"]
                       and r["fraction"][0] == entry["fraction"]]
            if len(strokes) != 1 or strokes[0]["initial_Pa"] != entry["shear_Pa"]:
                raise ValueError("expected a unique active reentry stroke")
            t = .0005*((entry["leg"]-exit_row["leg"])+entry["fraction"]-exit_row["fraction"])
            e = math.hypot(*exit_row["shear_Pa"])
            c = strokes[0]["cap_Pa"][0]
            y = math.hypot(*entry["shear_Pa"]) if recorded else min(c, e*math.exp(-500*t))
            events.append(dict(gap_s=t, exit_norm_Pa=e, entry_cap_Pa=c,
                               area_m2=area, stiffness_Pa_m=strokes[0]["stiffness_Pa_m"],
                               entry_norm_Pa=[max(0., y-1.), y+1.]))
            points.append(position)
    source = "saved entry" if recorded else "synthetic 500/s entry"
    return dict(kind="pair_memory", metadata=dict(source=source+" on synthetic fixed motion",
                shoe_yz_m=points), maximum_rate_per_s=1e4, events=events)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("motion", type=Path)
    parser.add_argument("--recorded", action="store_true")
    args = parser.parse_args()
    source = loads(args.motion.read_text())
    rows = source if isinstance(source, list) else source["corrected"]
    print(json.dumps(study(rows, recorded=args.recorded), allow_nan=False))

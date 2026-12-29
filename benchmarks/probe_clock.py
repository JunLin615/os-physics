"""Compare prescribed timing drift and two zero resets on one thermometer record."""
import json
from pathlib import Path


def request():
    data = json.loads((Path(__file__).resolve().parents[1]/"studies/probe_events.json").read_text())
    data["scenarios"] = [dict(delay_s=delay, resets_s=resets)
                         for resets in ([3.], [2., 3.])
                         for delay in (0., [0., .04, .2, -.1, 0.])]
    return data


if __name__ == "__main__":
    print(json.dumps(request(), allow_nan=False))

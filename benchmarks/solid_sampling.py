"""Independent triggers on two filtered gauges of a synthetic cube."""
import json
from benchmarks.solid_pair import request as pair


def request():
    data = pair()
    data["gauges"]["side"]["sample_times_s"] = [0., .1, .5]
    data["gauges"]["top"]["sample_times_s"] = [.55, .95]
    return data


if __name__ == "__main__":
    print(json.dumps(request(), allow_nan=False))

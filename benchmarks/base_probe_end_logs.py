"""Synthetic piecewise-linear trace whose means match the rounded gate study."""
import argparse
import json

from .base_probe_ends import request as ends


def request(radius_nm):
    data = ends(200.)
    data["density_groups"]["pair"]["zero_radius_m"] = [radius_nm*1.e-9, 0.]
    for name, probe in data["relative_probes"].items():
        logs = {}
        for endpoint, values in zip(("start", "end"), probe.pop("observed_ends_m"), strict=True):
            counts = [0]
            for mean in values:
                counts.append(2*round(mean*1.e9)-counts[-1])
            records = "".join(f"{t},{20-value}\n"
                              for t, value in zip([2, 9, 30, 40], counts, strict=True))
            logs[endpoint] = dict(source=f"Synthetic {name} {endpoint} indication", raw_unit="count",
                                  csv_text="tick,raw\n"+records, time_column="tick", value_column="raw",
                                  zero_raw=20, m_per_unit=-1.e-9, clock_offset_s=0.,
                                  seconds_per_tick=.001, max_gap_s=.021)
        probe["end_logs"] = logs
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--radius-nm", type=float, default=100.)
    print(json.dumps(request(parser.parse_args().radius_nm), allow_nan=False))

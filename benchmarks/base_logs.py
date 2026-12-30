"""Synthetic calibrated acceleration records applied to the two tetrahedron gauges."""
import argparse
import json

from .base_gauges import request as gauges


def request(steps=32):
    case = gauges(steps)
    del case["base_m_s2"]
    case["source"] = "Synthetic tetrahedron, bench-frame translation from two synthetic CSV logs"
    common = dict(raw_unit="count", seconds_per_tick=.001, zero_raw=10,
                  time_column="tick", value_column="raw", max_gap_s=.08)
    case["acceleration_logs"] = dict(
        axial=dict(**common, source="Synthetic z pulse", clock_offset_s=0.,
                   pattern=[0., 0., 1.], m_s2_per_unit=.01,
                   csv_text="tick,raw\n0,10\n7,110\n20,10\n100,10\n"),
        side=dict(**common, source="Synthetic reversed x pulse", clock_offset_s=-.002,
                  pattern=[1., 0., 0.], m_s2_per_unit=-.01,
                  csv_text="tick,raw\n2,10\n13,30\n42,10\n103,10\n"))
    return case


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=32)
    print(json.dumps(request(parser.parse_args().steps), allow_nan=False))

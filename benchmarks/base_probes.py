"""Synthetic calibrated pulse and local relative displacement held out for comparison."""
import json

from .base_logs import request as drive


def request():
    data = drive(1)
    del data["gauges"], data["pairs"]
    log = dict(source="Synthetic local displacement relative to the base", raw_unit="um",
               time_column="t", value_column="z", seconds_per_tick=.001, clock_offset_s=0.,
               zero_raw=0, m_per_unit=1e-6, max_gap_s=.02,
               csv_text="t,z\n0,0\n5,-1\n10,-12\n20,-67\n40,-11\n")
    probe = dict(frame="bench", point_m=[.2, 0., .4], axis=[0., 0., 1.], tolerance_m=1e-10,
                 windows_s=[[.002, .009], [.009, .03]], log=log)
    data["relative_probes"] = dict(side=probe)
    return data


if __name__ == "__main__":
    print(json.dumps(request(), allow_nan=False))

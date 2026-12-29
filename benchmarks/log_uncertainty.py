"""Propagate shared timing and calibration errors across exposure windows."""
import argparse
import json

from os_physics.modal_design import solve
if __package__:
    from .sensor_csv import logs
else:
    from sensor_csv import logs


def data():
    case = logs(1.)
    case["source"] = "Synthetic CSV with additional independent acquisition errors per sensor"
    for row in case["sensor_logs"].values():
        row["uncertainty"] = dict(sample_std_raw=.5, zero_std_raw=1.,
                                  relative_gain_std=.001, clock_std_s=20.e-6)
    return case


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    case = data()
    print(json.dumps(case if args.emit else solve(**case)["layouts"]["pair"]["fit"]["channels"]["sum"]))

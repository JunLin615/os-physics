"""Reconstruct a synthetic decay from two asynchronous ADC traces."""
import argparse
import json

import numpy as np

from os_physics.modal_design import solve
if __package__:
    from .sensor_reconstruction import study
else:
    from sensor_reconstruction import study


def logs(step_ms):
    data = study()
    data.pop("readings_m")
    data["source"] = "Synthetic calibrated CSV, no acquisition noise, assumed 1 nm after averaging"
    data["sensor_logs"] = {}
    for name, q, v, lag, gain in (("x", 1e-6, 1e-4, 0., 1e-9), ("y", -2e-6, 2e-4, .0003, -2e-9)):
        ticks = np.arange(-step_ms, 76+step_ms, step_ms)
        t = ticks*.001+lag
        w = np.sqrt(4000.)
        pole = w*(-.02+1j*np.sqrt(1-.02**2))
        z = ((q-1j*(v-q*pole.real)/pole.imag)*np.exp(t*pole)).real
        values = [f"{x},{reading}" for x, reading in zip(ticks, z/gain+3000)]
        data["sensor_logs"][name] = dict(
            source="synthetic damped sinusoid", csv_text="tick,reading\n"+"\n".join(values),
            time_column="tick", value_column="reading", raw_unit="count", seconds_per_tick=.001,
            clock_offset_s=lag, zero_raw=3000, m_per_unit=gain)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(logs(1.)))
    else:
        expected = np.array(study()["readings_m"]["sum"])
        for step in (2., 1., .5):
            fit = solve(**logs(step))["layouts"]["pair"]["fit"]
            error = np.asarray(fit["channels"]["sum"]["predicted_m"])-expected
            print(json.dumps(dict(step_ms=step, max_error_m=float(max(abs(error))))))

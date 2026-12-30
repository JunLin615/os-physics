"""Compare uniform and time-local thermal error allowances at fixed gates."""
import json

from benchmarks.pulse_projection import consistent, partial, solve


def challenge():
    data = partial()
    data["segments"][0]["conductance_W_K"][0][0] = 1+1/16
    return data


def compare():
    inputs = dict(leak=partial(), coupled=partial(coupled=True), consistent=consistent(),
                  challenge=challenge())
    return {name: [row["window_J_s"] for row in solve(data)["mode_references"]["difference"]]
            for name, data in inputs.items()}


if __name__ == "__main__":
    print(json.dumps(compare(), allow_nan=False))

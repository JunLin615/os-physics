"""Retain only inputs needed for corrected reset-path thermal replay."""
import argparse
import hashlib
import json
import re
from pathlib import Path


def compact(rows):
    def select(row, names):
        return {name: row[name] for name in names.split()}

    path = []
    for row in rows:
        out = select(row, "shape nodes local_faces yz_m rock_rad mu force_N")
        out["residual_N"] = [row["residual_N"][-1]]
        out["structure"] = select(row["structure"], "displacement_m")
        out["platen"] = select(row["platen"], "layers E_Pa face_m")
        state = row["partner"]
        out["partner"] = select(state, "shoe_xyz_m platen_xyz_m kn_Pa_m kt_Pa_m")
        out["partner"]["resident"] = state["resident"]
        if path and out["partner"]["resident"]["reentry"] != "reset":
            raise ValueError("use the reset path")
        path.append(out)
    if len(path) != 5:
        raise ValueError("expected five saves on the corrected path")
    return path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paired", type=Path)
    raw = parser.parse_args().paired.read_bytes()
    data = dict(source_sha256=hashlib.sha256(raw).hexdigest(),
                corrected=compact(json.loads(raw)["corrected"]))
    # Keep each vector on one line without rounding the archived floats.
    print(re.sub(r"\[[-+.,0-9e\s]+\]", lambda m: json.dumps(json.loads(m[0])),
                 json.dumps(data, allow_nan=False, indent=2)))

"""Translate a triangular footprint across a synthetic fold and an outer boundary."""
import json
from pathlib import Path

from os_physics.patch_motion import solve


def study():
    data = json.loads((Path(__file__).resolve().parents[1]/"studies/patch_motion.json").read_text())
    # Scale the in-plane layout to a 20 mm coupon, retaining the nanometre field.
    for key in ("surface", "reference", "sensor"):
        data[key]["nodes_m"] = [[x*.01,y*.01,0.] for x,y,_ in data[key]["nodes_m"]]
    rows = []
    for offset in (-1., 0., 1.):
        for ramp in (False, True):
            # A right triangle of leg 9.5 mm, translated without changing gain.
            x = .01+offset*.001
            data["sensor"].update(nodes_m=[[x,0,0],[x,.0095,0],[x+.0095,0,0]],
                                  gains=[0,0,1] if ramp else [1,1,1])
            result = solve(**data)
            sensor = result["sensor"]
            row = dict(offset_mm=offset, ramp=ramp, status=sensor["status"],
                       uncovered_mm2=sensor["uncovered_m2"]*1e6)
            if result["relative"] is not None:
                row.update(mean_nm=result["relative"]["mean_m"][2]*1e9,
                           mean_y_nrad=result["relative"]["mean_rad"][1]*1e9,
                           final_residual_nm=sensor["residual_rms_m"][-1]*1e9)
            rows.append(row)
    return rows


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))

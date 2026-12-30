"""Synthetic shared gap and bath changes through a complete crosshead cycle."""
import argparse
import json
from pathlib import Path

from os_physics import solve
from .axial_three_flux import study


def cycle(cells, gap_nm, bath_K, rtol=1e-8):
    path = Path(__file__).resolve().parents[1]/"examples"/"axial_bank_cycle.json"
    case = json.loads(path.read_text())
    out = solve(dict(case,cells=cells,rtol=rtol,branch_ceiling_K=322.,
                     times_s=[0,5,6,7,8,9,10],
                     gap_m=[v+gap_nm*1e-9 for v in case["gap_m"]],
                     bath_steps=[[s,[v+bath_K for v in temps]] for s,temps in case["bath_steps"]]))
    if not out["branch_check"]["sufficient"]:
        raise ArithmeticError("positive capacity bound unresolved")
    return [dict(time_s=r["time_s"],compression_N=r["compression_N"],
                 right_overlap_nm=1e9*(r["free_overlap_m"][2]-r["head_travel_m"][2]))
            for r in out["history"][1:]]


def compare(hz,cells,gap_nm,bath_K,rtol=1e-8):
    ref = study(hz,post=True,gap_nm=gap_nm,bath_K=bath_K)
    ref["cell_runs"] = {}
    for n in cells:
        rows = cycle(n,gap_nm,bath_K,rtol)
        for r,q in zip(rows,ref["snapshots"],strict=True):
            if r["time_s"]!=q["time_s"]:
                raise ValueError("unaligned comparisons")
            r["right_minus_flux_N"] = r["compression_N"][2]-q["compression_N"][2]
            r["right_minus_flux_nm"] = r["right_overlap_nm"]-q["right_overlap_nm"]
        ref["cell_runs"][n] = rows
    return ref


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--hz",type=int,default=128)
    p.add_argument("--cells",nargs="+",type=int,default=[8,16,32])
    p.add_argument("--gap-nm",type=float,default=0.)
    p.add_argument("--bath-K",type=float,default=0.)
    p.add_argument("--rtol",type=float,default=1e-8)
    print(json.dumps(compare(**vars(p.parse_args())),allow_nan=False))

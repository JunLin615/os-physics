"""Audit local transcription of an independent public Type T comparison."""

import argparse
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path

from os_physics import solve
from os_physics.type_t import temperature

PDF = "0f1142596f0d5529e9922fd0adaa9d4b3650d7cf19655df4f977bfaabe1f2246"
TABLE = "4095538096146d1ac408fe1ebaef304361bc6227daed60ae6a272edea54a5e74"


def read(pdf, table):
    if sha256(pdf.read_bytes()).hexdigest()!=PDF:
        raise ValueError("expected original two-page calibration PDF")
    raw = table.read_text(encoding="ascii")
    if sha256(raw.encode("ascii")).hexdigest()!=TABLE:
        raise ValueError("check local transcription, printed precision, signs and row order")
    return [tuple(map(Decimal,line.split(","))) for line in raw.splitlines()]


def interval(x,r):
    return [float(x-r),float(x+r)]


def model(rows, width, endpoints):
    standards,holdouts = {},{}
    for i,(applied,_,mv) in enumerate(rows):
        target = standards if not endpoints or i in (0,3) else holdouts
        target[str(i+1)] = dict(hot_C=interval(applied,width),
                                reading_uV=interval(mv*1000,Decimal(".05")))
    return dict(kind="type_t_calibration",source="Independent Type T reel comparison",
                reference_C=[0,0],gain=[.95,1.05],offset_uV=[-100,100],
                standards=standards,holdouts=holdouts,diagnose=True)


def study(rows):
    result = {}
    for label,width in [("display",Decimal(".0005")),("sensitivity",Decimal(".3205"))]:
        both = solve(model(rows,width,True))
        all_rows = solve(model(rows,width,False))
        result[label] = dict(endpoints=both["feasible"],all_rows=all_rows["feasible"],
                             minimum_extra_uV=all_rows["residual"]["minimum_extra_uV"])
        if both["feasible"]:
            result[label].update(interior=[x["compatible"] for x in both["holdouts"].values()],
                                 joint=both["joint_compatible"])
    gaps = []
    for _,calculated,mv in rows:
        a,b = interval(mv*1000,Decimal(".05"))
        c,d = interval(calculated,Decimal(".0005"))
        gaps.append(max(0.,temperature(a)-d,c-temperature(b)))
    result.update(inversion_overlaps=gaps.count(0.),max_gap_K=max(gaps))
    return result


def conversion(rows):
    pairs = {str(i+1):dict(indicated_C=interval(calculated,Decimal(".0005")),
                           compensated_uV=interval(mv*1000,Decimal(".05")))
             for i,(_,calculated,mv) in enumerate(rows)}
    return solve(dict(kind="type_t_conversion",source="Independent wire comparison",pairs=pairs))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf",type=Path)
    p.add_argument("table",type=Path)
    p.add_argument("--conversion",action="store_true")
    args = p.parse_args()
    rows = read(args.pdf,args.table)
    if args.conversion:
        print(json.dumps(conversion(rows),allow_nan=False))
    else:
        print(json.dumps([study(rows[i:i+5]) for i in (0,5,10)],allow_nan=False))

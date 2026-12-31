"""Write an installed transient thermal case to a field journal."""

import argparse
import json
from pathlib import Path

from . import project, thermal


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory")
    parser.add_argument("input",type=Path)
    for key in ("source","frame","revision"):
        parser.add_argument("--"+key,required=True)
    parser.add_argument("--resume",action="store_true")
    parser.add_argument("--budget",type=int,help="maximum new intervals")
    parser.add_argument("--analysis",choices=["thermal_loop","solid_loop"])
    parser.add_argument("--time-budget-s",type=float)
    args = parser.parse_args()
    try:
        case = project.loads(args.input.read_text(encoding="utf8"))
        stream = thermal.stream
        if args.analysis == "thermal_loop":
            from .lens_cooling import stream_loop
            stream = stream_loop
        options = dict(frame=args.frame)
        if args.analysis == "solid_loop":
            from .solid_loop import stream
            if args.frame != case["frame"]:
                raise ValueError("use the solid loop frame")
            options = {}
        result = stream(args.directory,case,source=args.source,time_budget_s=args.time_budget_s,
                                **options,revision=args.revision,
                                resume=args.resume,budget=args.budget)
        summary = {k:result[k] for k in ("complete","advanced","residual_W","elapsed_s",
                                         "time_budget_s","overrun_s","totals") if k in result}
        print(json.dumps(dict(steps=result["journal_steps"],time_s=result["times_s"][-1],
                              **summary),allow_nan=False))
    except (ValueError,TypeError,KeyError,IndexError,ArithmeticError,RuntimeError,OSError,
            AttributeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
